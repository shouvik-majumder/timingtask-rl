"""Recurrent-network model of first-lick times in the self-timed licking task.

A gated recurrent unit (GRU) runs over the trials of a session and returns, for every trial, a
predictive distribution of the first-lick time: a mixture of log-normal components and one
exponential component. The network is trained across animals with animal folds, and every trial is
predicted by networks trained without its animal.

Modules
    data     trial tables and network inputs
    model    network and lick-time mixture
    train    training with animal folds (command line: python -m ttgru.train)
    predict  ensemble prediction (command line: python -m ttgru.predict)
    score    scores of a prediction table
"""

__version__ = "0.1.0"
