# W = c v [u(phi)+u(eta)] + 4 v g (phi-eta) - 4 s c (phi+eta), u = 4(I_0s + I_0c - I_0p - I_0m) + pi (I_m - I_p);  L = (3/2) log 2 + I_c(phi) + I_c(eta)
import mpmath as mp
mp.mp.dps = 40
cot = {'s': mp.cot, 'c': lambda t: -mp.tan(t), 'p': lambda t: mp.cot(t + mp.pi / 4), 'm': lambda t: mp.cot(t + 3 * mp.pi / 4)}
I0 = lambda a, x: mp.quad(lambda t: t * cot[a](t), [0, x])
I1 = lambda a, x: mp.quad(cot[a], [0, x])
u = lambda x: 4 * (I0('s', x) + I0('c', x) - I0('p', x) - I0('m', x)) + mp.pi * (I1('m', x) - I1('p', x))
for row in open('ref_W.txt'):
    al, th, W, L = map(mp.mpf, row.split())
    be = mp.acos(mp.sin(al) * mp.cos(th)); phi = (al - be) / 4 + mp.pi / 8; eta = (al + be) / 4 - 3 * mp.pi / 8
    s, c, v, g = mp.sin(al), mp.cos(al), mp.cos(be), mp.sin(be)
    Ww = c * v * (u(phi) + u(eta)) + 4 * v * g * (phi - eta) - 4 * s * c * (phi + eta)
    Lw = mp.mpf(3) / 2 * mp.log(2) + I1('c', phi) + I1('c', eta)
    print("alpha", mp.nstr(al, 3), "W word - W", mp.nstr(Ww - W, 5), " L word - L", mp.nstr(Lw - L, 5))
