# A 320-atom Kob-Andersen 80:20 crystal with energy -7.517232 per atom

Cyrus White (whiteshade15), 26 December 2026. AI-assisted, not peer reviewed.

This repository gives a periodic crystal of the Kob-Andersen binary Lennard-Jones mixture with 320 atoms (256 A + 64 B). At zero pressure its potential energy is lower than that of the 320-atom structure hosted by the Cambridge Cluster Database (BLJ320).

| Structure | Energy per atom |
|---|---|
| BLJ320, Cambridge Cluster Database, downloaded and evaluated on 26 December 2026 | -7.5015459909 |
| `KA_320.txt`, this repository | **-7.5172322902** |

Energies are in units of eps_AA, lengths in units of sigma_AA.

## What is new and what is not

- **The idea is not new.** Fernández and Harrowell showed in 2003 [1] that the lowest-energy ordered state of this mixture is a coexistence of pure-A fcc and CsCl-type AB. This crystal is built on that idea: a slab of fcc A joined to a slab of CsCl-type AB.
- **Only the value at 320 atoms may be new.** A short literature search found no equal or lower energy for 320 atoms with this potential.
- **Two articles were not read in full**, because no free version was found: [1] (abstract only) and [2]. Either may contain relevant earlier results.
- **There is no proof of optimality.** This is a local minimum, and a lower energy may exist.
- For very large cells, separated fcc A and CsCl AB give -7.58492 per atom with this potential, so values between the two are expected as the cell grows.

## Potential

For a pair of types a and b at distance r < rc, with s = sigma_ab, rc = 2.5 s and q = s/rc = 0.4:

    phi(r) = 4 eps_ab [ (s/r)^12 - (s/r)^6 + (6 q^12 - 3 q^6) (r/rc)^2 - 7 q^12 + 4 q^6 ]

and phi(r) = 0 beyond rc. Energy and force both vanish at the cutoff (Stoddard-Ford quadratic smoothing). This is equation (18) of Amsler and Goedecker [3], with the same parameters:

| | AA | AB | BB |
|---|---|---|---|
| sigma | 1 | 0.8 | 0.88 |
| eps | 1 | 1.5 | 0.5 |

The pressure is zero and the cell is free: neither density nor volume is imposed. The resulting density is 1.26495. Energies computed with another cutoff or at a fixed density cannot be compared with these.

With this potential, the three files hosted in Cambridge give -7.4903298249 (BLJ60), -7.4280944895 (BLJ256) and -7.5015459909 (BLJ320), with residual forces below 4e-7. The BLJ320 file describes a 40-atom cell, repeated 8 times.

## Method

Slabs of fcc A and CsCl-type AB were cut along randomly drawn orientations, matched on a small common in-plane cell and relaxed with a free cell. The best structure started from fcc (122) against CsCl (013), with about 5% mismatch before relaxation.

## Files

- `KA_320.txt`: line 1, number of atoms and energy per atom; lines 2 to 4, cell vectors; then type and Cartesian x y z for each atom.
- `check.py`: recomputes energy, forces and stress from the coordinates.

    python3 check.py KA_320.txt
    python3 check.py KA_320.txt mp

Expected: E/N = -7.5172322902, largest force about 3e-10, largest stress about 1e-12.

## References

1. J. R. Fernández and P. Harrowell, "Crystal phases of a glass-forming Lennard-Jones mixture", Phys. Rev. E 67, 011403 (2003). https://doi.org/10.1103/PhysRevE.67.011403
2. J. R. Fernández and P. Harrowell, "Ordered binary crystal phases of Lennard-Jones mixtures", J. Chem. Phys. 120, 9222 (2004). https://doi.org/10.1063/1.1689642
3. M. Amsler and S. Goedecker, "Crystal structure prediction using the minima hopping method", J. Chem. Phys. 133, 224104 (2010). https://arxiv.org/abs/1007.2003
4. T. F. Middleton, J. Hernández-Rojas, P. N. Mortenson and D. J. Wales, "Crystals of binary Lennard-Jones solids", Phys. Rev. B 64, 184201 (2001).
5. Cambridge Cluster Database, BLJ320: https://www-wales.ch.cam.ac.uk/~wales/CCD/NEW_BINARY_LJ_MINIMA/BLJ_320_prim.ascii

## License

[Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). Full text in `LICENSE`. Credit: Cyrus White (whiteshade15).
