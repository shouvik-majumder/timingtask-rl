function [bS, PS] = ttKalmanSmooth(K)
%TTKALMANSMOOTH  Fixed-interval (Rauch-Tung-Striebel) smoother for coefficients that follow random walks.
%
%   [bS, PS] = ttKalmanSmooth(K)
%
%   K is the output of ttKalman (smooth true), ttKalmanT or ttKalmanMix (keepP true), with fields
%   bPred, bFilt (n x d) and PPred, PFilt (d x d x n, covariances divided by s2). For t = n-1..1,
%     J_t = PFilt_t / PPred_(t+1)
%     bS_t = bFilt_t + J_t (bS_(t+1) - bPred_(t+1))
%     PS_t = PFilt_t + J_t (PS_(t+1) - PPred_(t+1)) J_t'
%   with bS_n = bFilt_n and PS_n = PFilt_n. bS(t, :) is E[b_t | all trials] and PS(:, :, t) its
%   covariance divided by s2. For ttKalmanT and ttKalmanMix the filter is approximate (weights or
%   component probabilities replaced by their expectations), and the smoother inherits the
%   approximation.
bS = K.bFilt; PS = K.PFilt; n = size(bS, 1);
for t = n - 1:-1:1
    J = K.PFilt(:, :, t) / K.PPred(:, :, t + 1);
    bS(t, :) = K.bFilt(t, :) + (bS(t + 1, :) - K.bPred(t + 1, :)) * J';
    PS(:, :, t) = K.PFilt(:, :, t) + J * (PS(:, :, t + 1) - K.PPred(:, :, t + 1)) * J';
end
end
