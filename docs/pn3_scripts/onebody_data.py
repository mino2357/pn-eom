"""Coefficient of (G_N m_a)^n m_b of the Fokker Lagrangian at c^-k from the single-body metric (onebody_eval.py):
L = finite + pole*(1/ep - n ln(D qbar^(1/2)/l0)),  d = 3 + ep;  SECTOR[(n, k)] = {"finite": ..., "pole": ...}.
Symbols: an_i = n-th time derivative of y_a^i (heavy body), b1_i = velocity of b, d_i = y_a^i - y_b^i, D = |d|.
The data are read from the store of accepted results (accepted/onebody.json, see registry.py); nothing is stored in this file."""
import registry
SECTOR={tuple(int(x) for x in k.split(',')):v for k,v in registry.load('onebody')['SECTOR'].items()}
