"""Coefficient of G^2 m_a^2 m_b of the Fokker Lagrangian at c^-k (k = 2, 4, 6):  L = FINITE + POLE*(1/ep - 2 ln(D qbar^(1/2)/l0)),  d = 3 + ep.
Symbols: an_i, bn_i = n-th time derivatives of y_a^i, y_b^i; d_i = y_a^i - y_b^i; D = |d|.
The data are read from the store of accepted results (accepted/g2_m2m1.json, see registry.py); nothing is stored in this file."""
import registry
_d=registry.load('g2_m2m1')
FINITE={int(k):v for k,v in _d['FINITE'].items()}; POLE={int(k):v for k,v in _d['POLE'].items()}
