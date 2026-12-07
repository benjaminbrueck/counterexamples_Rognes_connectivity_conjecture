#!/usr/bin/env python3
"""Write a PERF_SerialPerfectComputation namelist for the Voronoi (well-rounded perfect-form) complex of
GL_2(O_F), F = Q(sqrt d), d squarefree > 1; O_F = Z[w], w^2 = S w - P.

usage: gen_namelist.py d outdir [extra_queries]
  writes outdir/id4.txt (4x4 identity, used as Hecke matrix to reach the homology step) and outdir/d<d>.nml.
  Output files of the program: outdir/d<d>.norb (orbit counts per level), d<d>.homology, d<d>.cells.

Conventions: S = 1, P = (1-d)/4 for d = 1 mod 4; S = 0, P = -d for d = 2,3 mod 4. Disc D = S^2 - 4P (asserted).
Program level index i (0 = perfect forms) = Voronoi degree n = 5 - i.
Namelist keys checked against the pinned source (src_perfect/perfect_tspace.h, src_latt/Tspace_Namelist.h,
src_perfect/PERF_SerialPerfectComputation.cpp). RealImagSum must be 0 or 1 (checked in Tspace_Namelist.h).
Group: ListComm = Use_realimag (matrices commuting with multiplication by w), PtGroupMethod = Trivial
(point group {+-1}); no Galois conjugation (the key UseOuterElements of older versions does not exist in the pinned source).
"""
import sys, os

def sp(d):
    assert d > 1 and all(d % (p * p) for p in range(2, int(d ** 0.5) + 1)), "d must be squarefree > 1"
    if d % 4 == 1:
        S, P = 1, (1 - d) // 4
        D = d
    else:
        assert d % 4 in (2, 3)
        S, P = 0, -d
        D = 4 * d
    assert S * S - 4 * P == D
    return S, P, D

def namelist(d, outdir, extra=""):
    S, P, D = sp(d)
    q = f"{outdir}/d{d}"
    return f'''&DATA
 arithmetic = "gmp"
 ComputeComplex = T
 ComputeBoundary = T
 ComputePartialContractingHomotopy = T
 OnlyWellRounded = T
/

&QUERIES
 FileListNumberOrbit = "{q}.norb"
 FileCells = "{q}.cells"
 IndexCell = 0
{extra}/

&HECKE
 FileHeckeMatrix = "{outdir}/id4.txt"
 HeckeMethod = "Dual"
 FileHeckeHomology = "{q}.homology"
 SubgroupType = "Full"
 SubgroupLevel = 1
 HeckeHomologyPrime = 0
 OnlyWellRoundedHomology = T
 HeckeHomologyAllLevels = T
 HeckeBoundaryMap = F
/

&TSPACE
 TypeTspace = "RealQuad"
 FileLinSpa = "unset.linspa"
 SuperMatMethod = "NotNeeded"
 ListComm = "Use_realimag"
 PtGroupMethod = "Trivial"
 FileListSubspaces = "unset"
 RealImagDim = 2
 RealImagSum = {S}
 RealImagProd = {P}
/
'''

if __name__ == "__main__":
    d = int(sys.argv[1]); out = sys.argv[2]
    extra = sys.argv[3] if len(sys.argv) > 3 else ""
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/id4.txt", "w") as f:
        f.write("4 4\n1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n")
    with open(f"{out}/d{d}.nml", "w") as f:
        f.write(namelist(d, out, extra))
    S, P, D = sp(d)
    print(f"d={d} D={D} S={S} P={P}")
