"""Network and lick-time mixture.

Network. The inputs x_t of trial t (see ttgru.data) pass through a linear layer with a GELU
nonlinearity, e_t = GELU(W x_t + b). A one-layer GRU runs over the trials of a session from a zero
state, h_t = GRU(e_t, h_{t-1}). A two-layer perceptron maps [h_t, e_t] to the parameters of the
predictive distribution of the lick time of trial t. Dropout acts on e_t at the GRU input and on
h_t at the GRU output. h_t depends on the trials 1 to t - 1 of the session through the previous-
trial inputs and on the before-cue covariates of trials 1 to t.

Mixture. The density of the lick time tau (s) is

    p(tau) = sum_k w_k LogNormal(tau; mu_k, sigma_k) + w_0 lambda exp(-lambda tau),   k = 1..K,

with weights from a softmax, sigma_k = softplus(.) + 0.03 and log lambda clipped to [-4, 4].
Log densities are per second.
"""
import math

import torch
import torch.nn as nn
import torch.nn.functional as F


class LickTimeGRU(nn.Module):
    """GRU over the trials of a session with a mixture output per trial.

    forward(x) takes inputs [sessions, trials, n_inputs] and returns raw mixture parameters
    [sessions, trials, 3 K + 2] for Mixture.from_output. The recurrent state starts at zero.
    """

    def __init__(self, n_inputs, hidden=128, n_lognormal=6, dropout=0.1):
        super().__init__()
        self.n_lognormal = n_lognormal
        self.embed = nn.Sequential(nn.Linear(n_inputs, hidden), nn.GELU())
        self.gru = nn.GRU(hidden, hidden, batch_first=True)
        self.drop = nn.Dropout(dropout)
        self.head = nn.Sequential(nn.Linear(2 * hidden, hidden), nn.GELU(), nn.Linear(hidden, 3 * n_lognormal + 2))

    def forward(self, x):
        e = self.embed(x)
        h, _ = self.gru(self.drop(e))
        return self.head(torch.cat([self.drop(h), e], -1))


class Mixture:
    """Mixture of K log-normal and J exponential components over the lick time (s).

    log_w [..., K + J] log weights (log-normal components first), mu and sigma [..., K] in log s,
    log_rate [..., J] in log(1/s). The methods take the log lick time, shape [...].
    """

    def __init__(self, log_w, mu, sigma, log_rate):
        self.log_w, self.mu, self.sigma, self.log_rate = log_w, mu, sigma, log_rate

    @classmethod
    def from_output(cls, out, n_lognormal):
        """Mixture with one exponential component from the raw network output [..., 3 K + 2]."""
        k = n_lognormal
        return cls(torch.log_softmax(out[..., :k + 1], -1), out[..., k + 1:2 * k + 1],
                   F.softplus(out[..., 2 * k + 1:3 * k + 1]) + 0.03, out[..., 3 * k + 1:].clamp(-4, 4))

    @classmethod
    def average(cls, members):
        """Equal-weight mixture of the given mixtures (an ensemble of networks)."""
        k = members[0].mu.shape[-1]
        shift = math.log(len(members))
        return cls(torch.cat([m.log_w[..., :k] for m in members] + [m.log_w[..., k:] for m in members], -1) - shift,
                   torch.cat([m.mu for m in members], -1), torch.cat([m.sigma for m in members], -1),
                   torch.cat([m.log_rate for m in members], -1))

    def log_density(self, log_t):
        """Log density of the lick time, log(1/s)."""
        y = log_t.unsqueeze(-1)
        ln = -0.5 * ((y - self.mu) / self.sigma) ** 2 - torch.log(self.sigma) - 0.5 * math.log(2 * math.pi) - y
        ex = self.log_rate - torch.exp(self.log_rate) * torch.exp(y)
        return torch.logsumexp(self.log_w + torch.cat([ln, ex], -1), -1)

    def cdf(self, log_t):
        """Probability of a lick time at or below exp(log_t)."""
        y = log_t.unsqueeze(-1)
        ln = 0.5 * (1 + torch.erf((y - self.mu) / (self.sigma * math.sqrt(2))))
        ex = 1 - torch.exp(-torch.exp(self.log_rate) * torch.exp(y))
        return (torch.exp(self.log_w) * torch.cat([ln, ex], -1)).sum(-1)

    def median(self):
        """Median lick time (s) by bisection of the cdf on [1e-6, 1e4] s."""
        lo = torch.full(self.log_w.shape[:-1], math.log(1e-6), dtype=self.mu.dtype, device=self.mu.device)
        hi = torch.full_like(lo, math.log(1e4))
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            below = self.cdf(mid) < 0.5
            lo, hi = torch.where(below, mid, lo), torch.where(below, hi, mid)
        return torch.exp(0.5 * (lo + hi))
