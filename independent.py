"""Direct matrix and Fock-space checks independent of the rational calculator."""
from itertools import product
from math import sqrt
import numpy as np

rng = np.random.default_rng(6222)
eye = np.eye(2)
hx = np.array([[1, 1], [1, -1]])/sqrt(2)
hy = np.array([[1, 1], [1j, -1j]])/sqrt(2)


def power(matrix, n):
    result = np.ones((1,1))
    for _ in range(n):
        result = np.kron(result, matrix)
    return result


for n in range(2, 8):
    coincidences = []
    differences = []
    ident = np.eye(2**n)
    for basis in (eye, hx, hy):
        v0, v1 = (power(basis[:, k:k+1], n) for k in (0, 1))
        pp, mm = v0@v0.conj().T, v1@v1.conj().T
        coincidences.append(ident-pp-mm)
        differences.append(pp-mm)
    assert np.linalg.eigvalsh(sum(coincidences)-ident)[0] > -1e-10
    for i, j in [(1, 2), (2, 1)]:
        for sign in (-1, 1):
            bound = coincidences[0]+coincidences[j]+sign*differences[i]
            assert np.linalg.eigvalsh(bound)[0] > -1e-10
print("Full distinguishable path spaces, N=2..7: tail and both signed quadrature bounds passed.")


def rotation(U, cutoff):
    # Bosonic path rotation on normalized occupation vectors, via creation operators.
    states = [(n-k, k) for n in range(cutoff+1) for k in range(n+1)]
    index = {x:i for i,x in enumerate(states)}
    matrix = np.zeros((len(states), len(states)), complex)
    for column, counts in enumerate(states):
        coeff = {(0,0): 1.0}
        for path, nn in enumerate(counts):
            for t in range(1, nn+1):
                nxt = {}
                for occ, amplitude in coeff.items():
                    for out in range(2):
                        v = list(occ)
                        v[out] += 1
                        key = tuple(v)
                        nxt[key] = nxt.get(key, 0) + amplitude*U[out,path]*sqrt(v[out]/t)
                coeff = nxt
        for key, amplitude in coeff.items():
            matrix[index[key],column] = amplitude
    return states, matrix


cut = 6
ops = [rotation(U.conj().T, cut) for U in (eye,hx,hy)]
states = ops[0][0]
index = {v:i for i,v in enumerate(states)}
bins = np.array([int(a>0)+2*int(b>0) for a,b in states])
for _ in range(160):
    def local():
        psi = rng.normal(size=4)+1j*rng.normal(size=4)
        return psi/np.linalg.norm(psi)
    product_state = np.outer(local(), local())
    psi = np.array([product_state[a,b] if max(a,b)<4 else 0 for a,b in states])
    counts = [np.bincount(bins, weights=abs(R@psi)**2, minlength=4) for _, R in ops]
    z,x,y = counts
    bound = sum(max(0, abs(f[1]-f[2])-z[3]-g[3])**2 for f,g in [(x,y),(y,x)])
    assert bound <= 4*z[0]*z[3]+1e-12
print("160 independently generated product states with up to six photons passed the direct Fock test.")

for r,p in product((1,2,4,8),(0.1,0.7,1.0)):
    d = r+1
    rho = np.zeros((d*d,d*d))
    rho[0,0] = 1-p
    for k in range(1,d):
        v = np.zeros(d*d)
        v[k] = v[k*d] = 1/sqrt(2)
        rho += p/r*np.outer(v,v)
    pt = rho.reshape(d,d,d,d).transpose(0,3,2,1).reshape(d*d,d*d)
    ev = np.linalg.eigvalsh(pt)
    expected = (sqrt((1-p)**2+p*p/r)-(1-p))/2
    assert np.count_nonzero(ev < -1e-10) == 1
    assert abs(-ev[0]-expected)<1e-12
print("12 full partial-transpose spectra agree with the hidden-mode obstruction and bound.")

# Check conversion from the published logarithmic negativity for unequal weights too.
for weights in ([.2,.3,.5], [.1,.9], [1.], [.25]*4):
    for p in (0.,.17,.82,1.):
        d = len(weights)+1
        rho = np.zeros((d*d,d*d))
        rho[0,0] = 1-p
        for k,weight in enumerate(weights,1):
            v = np.zeros(d*d)
            v[k] = v[k*d] = 1/sqrt(2)
            rho += p*weight*np.outer(v,v)
        pt = rho.reshape(d,d,d,d).transpose(0,3,2,1).reshape(d*d,d*d)
        trace_norm = abs(np.linalg.eigvalsh(pt)).sum()
        assert abs(trace_norm-(p+sqrt((1-p)**2+p*p*sum(w*w for w in weights))))<1e-12
print("16 equal/unequal-weight and vacuum endpoints reproduce Yin and van Enk's trace norm.")
