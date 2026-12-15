"""
xyz2mol_tmc.py - XYZ of a transition metal complex -> RDKit Mol with dative bonds.

Strategy
  1. Detect connectivity from interatomic distances (covalent radii).
  2. Cut out the metal(s) and split the rest into ligands.
  3. For each ligand, try several charges, let RDKit assign bond orders, and keep
     the most chemically reasonable Lewis structure.
  4. Reassemble (XYZ atom order is kept), adding ligand->metal DATIVE bonds.
     Metal formal charge = total charge - sum of ligand charges.

"""
import argparse
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds
from rdkit.Geometry import Point3D

PT = Chem.GetPeriodicTable()
RDLogger.DisableLog("rdApp.*")   # failed trial charges are expected, keep quiet

# usual oxidation states, used to infer the total charge and to share it
# between metals. Edit to suit your data set.
COMMON_OX = {"V": (3, 4, 5), "Fe": (2, 3), "Co": (2, 3), "Ni": (2,), "Cu": (1, 2),
             "Zn": (2,), "Ru": (2, 3), "Rh": (1, 3), "Pd": (2,), "Ag": (1,),
             "Ir": (1, 3), "Pt": (2, 4), "Ti": (4, 3), "Cr": (0, 2, 3, 6),
             "Mn": (1, 2, 3), "Zr": (4,), "Mo": (0, 2, 4, 6), "W": (0, 2, 4, 6),
             "Re": (1, 3, 5), "Os": (2, 3), "Au": (1, 3), "Hf": (4,)}

# d-block metals (Sc-Zn, Y-Cd, La, Hf-Hg)
METALS = set(range(21, 31)) | set(range(39, 49)) | {57} | set(range(72, 81))
# charge of a ligand that is a single atom
MONOATOMIC = {"H": -1, "F": -1, "Cl": -1, "Br": -1, "I": -1,
              "O": -2, "S": -2, "Se": -2, "N": -3, "P": -3, "C": -4}


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    rows = [l.split() for l in lines[2:2 + n]]
    if len(rows) != n:
        raise ValueError(f"{path}: expected {n} atoms, found {len(rows)}")
    symbols = [r[0].capitalize() for r in rows]
    coords = np.array([r[1:4] for r in rows], dtype=float)
    return symbols, coords


# ---------------------------------------------------------------- connectivity
def connectivity(symbols, xyz, tol=0.40, metal_tol=0.45, mm_tol=0.30):
    """Return (set of ligand bonds, set of (donor, metal) bonds, set of M-M bonds)."""
    n = len(symbols)
    z = [PT.GetAtomicNumber(s) for s in symbols]
    rc = [PT.GetRcovalent(a) for a in z]
    dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    metals = [i for i in range(n) if z[i] in METALS]

    organic = set()
    for i in range(n):
        for j in range(i + 1, n):
            if z[i] in METALS or z[j] in METALS or 1 in (z[i], z[j]):
                continue
            if dist[i, j] <= rc[i] + rc[j] + tol:
                organic.add((i, j))
    # each H gets only its closest non-metal neighbour; hydrides get none
    for h in (i for i in range(n) if z[i] == 1):
        others = [j for j in range(n) if j != h and z[j] not in METALS]
        if not others:
            continue
        j = min(others, key=lambda k: dist[h, k])
        hydride = any(dist[h, m] < 2.0 and dist[h, m] < dist[h, j] for m in metals)
        if not hydride and dist[h, j] <= rc[h] + rc[j] + tol:
            organic.add(tuple(sorted((h, j))))

    nbrs = {i: set() for i in range(n)}
    for i, j in organic:
        nbrs[i].add(j)
        nbrs[j].add(i)

    coord = set()
    for m in metals:
        near = {i for i in range(n) if z[i] not in METALS
                and dist[i, m] <= rc[i] + rc[m] + metal_tol
                and not (z[i] == 1 and nbrs[i])}
        for i in near:
            # drop "through-space" C/S/P contacts behind a real donor
            # (e.g. the C of a kappa-2 carboxylate); keeps eta-n pi ligands
            behind = z[i] in (6, 15, 16) and any(
                z[k] in (7, 8, 16) and k in near and dist[i, m] > dist[k, m] + 0.25
                for k in nbrs[i])
            if not behind:
                coord.add((i, m))

    metal_metal = {(a, b) for a in metals for b in metals
                   if a < b and dist[a, b] <= rc[a] + rc[b] + mm_tol}
    return organic, coord, metal_metal


# ---------------------------------------------------------------- ligands
def lewis_penalty(mol, donors):
    """Lower = more reasonable Lewis structure."""
    cost = 0.0
    for a in mol.GetAtoms():
        q, s, donor = a.GetFormalCharge(), a.GetSymbol(), a.GetIdx() in donors
        cost += 100 * a.GetNumRadicalElectrons()
        # an atom donating to a metal should not be a cation (stops a P=C
        # "ylide" being drawn instead of the Cp- ring of dppf-type ligands)
        if q > 0 and donor:
            cost += 10.0
        if q < 0:
            if donor:
                c = {"C": 3.0, "N": 1.2, "P": 1.5}.get(s, 1.0)
            else:
                c = {"O": 2.0, "S": 2.5, "N": 5.0, "B": 1.0}.get(s, 10.0)
            cost += c * abs(q)
        elif q > 0:
            cost += {"N": 2.0, "P": 2.0, "S": 2.5, "O": 6.0}.get(s, 10.0) * q
    # P=C is almost always a poor drawing of a phosphonium / phosphino-aryl
    for b in mol.GetBonds():
        if (b.GetBondTypeAsDouble() == 2 and
                {b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()} == {"P", "C"}):
            cost += 4.0
    # [C-]#[O+] (carbonyl) and [C-]#[N+]R (isocyanide) are perfectly normal
    for b in mol.GetBonds():
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if a.GetSymbol() != "C":
            a, c = c, a
        if (b.GetBondType() == Chem.BondType.TRIPLE and a.GetSymbol() == "C"
                and a.GetFormalCharge() == -1 and c.GetFormalCharge() == 1
                and a.GetIdx() in donors):
            cost -= 8.0 if c.GetSymbol() == "O" else 4.0
    return cost


def perceive_ligand(symbols, xyz, atoms, bonds, donors):
    """
    atoms: global indices of one ligand. Returns (kekulized mol, charge).
    donors: global indices of the atoms bound to a metal.
    """
    local = {g: l for l, g in enumerate(atoms)}
    ldonors = {local[g] for g in donors if g in local}

    base = Chem.RWMol()
    for g in atoms:
        a = Chem.Atom(symbols[g])
        a.SetNoImplicit(True)
        base.AddAtom(a)
    for i, j in bonds:
        if i in local and j in local:
            base.AddBond(local[i], local[j], Chem.BondType.SINGLE)
    conf = Chem.Conformer(len(atoms))
    for g, l in local.items():
        conf.SetAtomPosition(l, Point3D(*map(float, xyz[g])))
    base.AddConformer(conf)

    if len(atoms) == 1:
        q = MONOATOMIC.get(symbols[atoms[0]], 0)
        base.GetAtomWithIdx(0).SetFormalCharge(q)
        return base.GetMol(), q

    electrons = sum(PT.GetAtomicNumber(symbols[g]) for g in atoms)
    best = None
    for q in (0, -1, 1, -2, 2, -3, -4):
        if (electrons - q) % 2:          # closed-shell ligands only
            continue
        mol = Chem.RWMol(base)
        try:
            rdDetermineBonds.DetermineBondOrders(
                mol, charge=q, allowChargedFragments=True,
                embedChiral=False)
            Chem.SanitizeMol(mol)
        except Exception:
            continue
        # also look at resonance forms (e.g. amidate N-C=O vs N=C-O-)
        forms = [mol.GetMol()]
        flags = Chem.UNCONSTRAINED_ANIONS | Chem.UNCONSTRAINED_CATIONS
        forms += [f for f in Chem.ResonanceMolSupplier(forms[0], flags, 200) if f]
        for f in forms:
            f = Chem.Mol(f)
            try:   # RDKit can return resonance forms that cannot be kekulized
                Chem.SanitizeMol(f)
                Chem.Kekulize(Chem.Mol(f))
            except Exception:
                continue
            cost = lewis_penalty(f, ldonors) + 0.5 * abs(q)
            if best is None or cost < best[0] - 1e-6:
                best = (cost, f, q)
    if best is None:
        formula = "".join(symbols[g] for g in atoms)
        raise ValueError(f"could not assign bond orders to ligand {formula}")
    mol = Chem.Mol(best[1])
    Chem.Kekulize(mol, clearAromaticFlags=True)
    return mol, best[2]


# ---------------------------------------------------------------- assembly
def common_states(names, metal_charge):
    """One usual oxidation state per metal adding up to metal_charge, or None."""
    for combo in itertools.product(*(COMMON_OX.get(n, (2, 3)) for n in names)):
        if sum(combo) == metal_charge:
            return combo
    return None


def xyz_to_mol(path, total_charge=None, verbose=False, **tolerances):
    """total_charge=None: infer the charge closest to 0 giving usual oxidation states."""
    symbols, xyz = read_xyz(path)
    organic, coord, metal_metal = connectivity(symbols, xyz, **tolerances)
    metals = [i for i, s in enumerate(symbols) if PT.GetAtomicNumber(s) in METALS]
    if not metals:
        raise ValueError("no transition metal found")
    donors = {d for d, _ in coord}

    # connected components of the metal-free graph
    parent = list(range(len(symbols)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in organic:
        parent[find(i)] = find(j)
    ligands = {}
    for i in range(len(symbols)):
        if i not in metals:
            ligands.setdefault(find(i), []).append(i)

    out = Chem.RWMol()
    for s in symbols:
        a = Chem.Atom(s)
        a.SetNoImplicit(True)
        out.AddAtom(a)

    ligand_charge = 0
    for atoms in ligands.values():
        lig, q = perceive_ligand(symbols, xyz, atoms, organic, donors)
        ligand_charge += q
        for a in lig.GetAtoms():
            t = out.GetAtomWithIdx(atoms[a.GetIdx()])
            t.SetFormalCharge(a.GetFormalCharge())
            t.SetNumRadicalElectrons(a.GetNumRadicalElectrons())
        for b in lig.GetBonds():
            out.AddBond(atoms[b.GetBeginAtomIdx()], atoms[b.GetEndAtomIdx()],
                        b.GetBondType())
        if verbose:
            d = [f"{symbols[i]}{i}" for i in atoms if i in donors]
            f = Chem.rdMolDescriptors.CalcMolFormula(lig)
            print(f"  ligand {f:14s} charge {q:+d}  donors {d or 'none (counter-ion/solvent)'}")

    for d, m in sorted(coord):
        out.AddBond(d, m, Chem.BondType.DATIVE)   # begin = donor, end = metal
    for a, b in metal_metal:
        out.AddBond(a, b, Chem.BondType.SINGLE)

    # metal charges
    names = [symbols[m] for m in metals]
    inferred = total_charge is None
    if inferred:
        total_charge = next((q for q in (0, 1, -1, 2, -2, 3, -3, 4, -4)
                             if common_states(names, q - ligand_charge)), 0)
    states = common_states(names, total_charge - ligand_charge)
    if states is None:   # unusual: split evenly and warn
        base, extra = divmod(total_charge - ligand_charge, len(metals))
        states = [base + (k < extra) for k in range(len(metals))]
        print("  WARNING: unusual oxidation state; check the charge", file=sys.stderr)
    if verbose:
        how = "INFERRED - please verify" if inferred else "given"
        print(f"  total charge {total_charge:+d} ({how})")
    for m, ox in zip(metals, states):
        atom = out.GetAtomWithIdx(m)
        atom.SetFormalCharge(ox)
        # odd electron count -> one unpaired electron (spin state is NOT known)
        mm = sum(1 for pair in metal_metal if m in pair)
        atom.SetNumRadicalElectrons((atom.GetAtomicNum() - ox - mm) % 2)
        if verbose:
            print(f"  metal  {symbols[m]}{m}: formal charge {ox:+d}, "
                  f"coordination number {sum(1 for _, x in coord if x == m)}")

    conf = Chem.Conformer(len(symbols))
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, Point3D(*map(float, p)))
    conf.Set3D(True)
    out.AddConformer(conf)

    mol = out.GetMol()
    Chem.SanitizeMol(mol)
    try:
        Chem.AssignStereochemistryFrom3D(mol)
    except Exception as e:   # can fail for sandwich (eta-n) centres
        print(f"  note: stereochemistry not assigned ({e})", file=sys.stderr)
    mol.SetIntProp("total_charge", total_charge)
    mol.SetBoolProp("charge_inferred", inferred)
    return mol