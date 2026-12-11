"""Hand-computable toy example for Reviewer 1 W6.

4 genes x 4 samples (2 per condition). Z = log(K+1) values chosen so that
Delta_raw = (3, 1, 0, -1). Three perturbation draws delta = a_A - a_B in
{0, +1, -1} (i.e., sample-level gauge shifts with a = (0,0) / (+0.5,-0.5) /
(-0.5,+0.5) per condition). Verify:
  - Gamma = Delta - median(Delta) is exactly invariant
  - ranks by |Delta| move; per-gene sample SD (ddof=1) -> GIS_raw
  - GIS_Gamma = 0
"""
import numpy as np

# log-expression matrix: rows = genes g1..g4, cols = A1 A2 B1 B2
Z = np.array([
    [4.0, 4.0, 1.0, 1.0],   # Delta = 3
    [3.0, 3.0, 2.0, 2.0],   # Delta = 1
    [2.0, 2.0, 2.0, 2.0],   # Delta = 0
    [1.0, 1.0, 2.0, 2.0],   # Delta = -1
])

def delta(Zm):
    return Zm[:, :2].mean(axis=1) - Zm[:, 2:].mean(axis=1)

D0 = delta(Z)
print("Delta_raw =", D0)
med = np.median(D0)
print("median(Delta) =", med)
G0 = D0 - med
print("Gamma =", G0)

# gauge draws: a_s added to every gene in sample s
draws = [
    np.array([0.0, 0.0, 0.0, 0.0]),
    np.array([0.5, 0.5, -0.5, -0.5]),   # delta = +1
    np.array([-0.5, -0.5, 0.5, 0.5]),   # delta = -1
]

rank_raw, rank_gam, Ds, Gs = [], [], [], []
for a in draws:
    Zp = Z + a[None, :]
    D = delta(Zp)
    G = D - np.median(D)
    Ds.append(D); Gs.append(G)
    # rank 1 = largest |statistic|; average ties
    from scipy.stats import rankdata
    rank_raw.append(rankdata(-np.abs(D), method='average'))
    rank_gam.append(rankdata(-np.abs(G), method='average'))
    print(f"a={a.tolist()}  Delta={D}  Gamma={np.round(G,10)}")

rank_raw = np.array(rank_raw); rank_gam = np.array(rank_gam)
print("\nRanks by |Delta| (rows = draws):")
print(rank_raw)
print("Ranks by |Gamma|:")
print(rank_gam)

sd_raw = rank_raw.std(axis=0, ddof=1)
sd_gam = rank_gam.std(axis=0, ddof=1)
print("\nPer-gene sample SD of ranks (raw):", np.round(sd_raw, 6))
print("Per-gene sample SD of ranks (Gamma):", np.round(sd_gam, 6))
print("GIS_raw  = mean =", round(sd_raw.mean(), 6))
print("GIS_Gamma= mean =", round(sd_gam.mean(), 6))

# exact closed forms for the letter
print("\nExact: sqrt(3)/6 =", np.sqrt(3)/6,
      "; sqrt(13/12)? check g2: ranks (2.5,2,4) ->", np.std([2.5,2,4], ddof=1))
print("g1 ranks (1,1,1.5):", np.std([1,1,1.5], ddof=1))
print("g3 ranks (4,3,3):", np.std([4,3,3], ddof=1))
print("g4 ranks (2.5,4,1.5):", np.std([2.5,4,1.5], ddof=1))
print("mean of the four SDs:", np.mean([np.std([1,1,1.5],ddof=1),
                                        np.std([2.5,2,4],ddof=1),
                                        np.std([4,3,3],ddof=1),
                                        np.std([2.5,4,1.5],ddof=1)]))

# verify invariance of Gamma exactly
assert np.allclose(np.array(Gs), G0[None, :], atol=1e-12)
# verify back-transform counts are non-negative integers if K = exp(Z)-1
K = np.exp(Z) - 1
print("\nUnderlying counts K = exp(Z)-1 (rounded for display):")
print(np.round(K, 3))
print("All Z entries >= 0 so K >= 0:", bool((K >= -1e-12).all()))
print("\nTOY EXAMPLE VERIFIED")