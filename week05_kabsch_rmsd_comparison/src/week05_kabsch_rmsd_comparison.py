#!/usr/bin/env python
# coding: utf-8

# In[31]:


""" 1. Setting up the control test using Biopython """
import numpy as np
from Bio.PDB import PDBParser, Superimposer

def extract_ca_atoms(pdb_file: str, chain_id: str = "A", model_id: int = 0):
    # Retrieves the Atom objects of the C-alpha atoms in a chain
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("prot", pdb_file)
    model = structure[model_id]
    chain = model[chain_id]

    atoms = []
    for residue in chain:
        if residue.id[0] == " " and "CA" in residue:
            ca = residue["CA"]
            atoms.append(ca)

    return atoms

def rmsd_biopython(atoms_fixed, atoms_moving):
    # Calculates the reference's RMSD using Bio.PDB.Superimposer
    sup = Superimposer()
    sup.set_atoms(atoms_fixed, atoms_moving)
    return sup.rms


# In[32]:


""" 2. Implementation of the Kabsch algorithm using NumPy """
import numpy as np
def kabsch_rmsd(P, Q):
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    # Check input and calculate centroids 
    assert P.shape == Q.shape and P.ndim == 2 and P.shape[1] == 3, (
        "P and Q have to have shape (N,3)"
    )

    centroid_P = np.mean(P, axis=0) # shape: (3,)
    centroid_Q = np.mean(Q, axis=0) # shape: (3,)

    # Centring on the origin
    P_centered = P - centroid_P # shape: (N,3)
    Q_centered = Q - centroid_Q # shape: (N,3)

    # Cross-covariance matrix H
    H = P_centered.T @ Q_centered # (3, N) @ (N, 3) -> shape: (3, 3)

    # SVD decomposition
    U, S, Vt = np.linalg.svd(H)

    # Calculation of the rotation matrix R and correction for reflection
    d = np.linalg.det(U @ Vt)
    D = np.diag([1.0, 1.0, 1.0 if d>0 else -1.0]) # Diagonal correction matrix: +1 for pure rotation, -1 on the last axis for reflection
    R = U @ D @ Vt # shape: (3, 3), det(R) == +1

    # Application of R and Calculation of the RMSD 
    P_aligned = P_centered @ R # shape: (N, 3)

    diff = P_aligned - Q_centered
    rmsd = np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))
    return float(rmsd)


# In[33]:


""" 3. Comparison of RMSD values obtained using NumPy and Biopython """
def comparison_kabsch_biopython(pdb_1, pdb_2, chain_id: str = "A"):
    atoms_fixed = extract_ca_atoms(pdb_1, chain_id = chain_id)
    atoms_moving = extract_ca_atoms(pdb_2, chain_id = chain_id)

    assert len(atoms_fixed) == len(atoms_moving) and len (atoms_fixed) > 0, (
        f"Different or zero number of CA: {len(atoms_fixed)} vs {len(atoms_moving)}"
    )

    Q = np.array([atom.get_coord() for atom in atoms_fixed], dtype=float)
    P = np.array([atom.get_coord() for atom in atoms_moving], dtype=float)

    my_rmsd = kabsch_rmsd(P, Q)
    ref_rmsd = rmsd_biopython(atoms_fixed, atoms_moving)
    diff = abs(my_rmsd - ref_rmsd)

    print(f"Kabsch Numpy: {my_rmsd:.6} Å | Biopython: {ref_rmsd:.6f} Å | Diff: {diff:.2e} Å")
    assert diff < 1e-3, f"Difference >= 0.001 Å: {diff}"  # Required tolerance 0.001 Å

    return {"kabsch_rmsd": my_rmsd, "biopython_rmsd": ref_rmsd, "diff": diff}


# In[3]:


""" Immediate summary test (without PDB files) """

import numpy as np
def rotation_matrix_z(angle_deg):
    theta = np.radians(angle_deg)
    c, s = np.cos(theta), np.sin(theta)
    return np.array([
        [c, -s, 0.0],
        [s, c, 0.0],
        [0.0, 0.0, 1.0],
    ])


# In[4]:


# Generate Q reference coordinates (e.g 50 points in 3D)
rng = np.random.default_rng(42)
Q = rng.normal(loc=0.0, scale=10.0, size=(50, 3))

# Create P by rotating Q 35 degrees around Z and adding a translation
R_true = rotation_matrix_z(35.0)
t_true = np.array([12.5, -7.3, 4.1])
P = (Q @ R_true) + t_true

# Calculate the RMSD using Kabsch
rmsd = kabsch_rmsd(P, Q)
print(f"R_true determinant: {np.linalg.det(R_true):.6f}")
print(f"RMSD for rigid transformation: {rmsd:.3e} Å")

#Tolerance of 0.001 Å (1e-3) specified for the exercise
assert rmsd < 1e-3, f"Unexpectedly high RMSD: {rmsd}"



# In[34]:


""" Test with two real proteins: Homo sapiens and Sus scrofa Hemoglobin alpha protein """

result_1 = comparison_kabsch_biopython("Hs_hb.pdb", "Ss_hb.pdb", chain_id="A")


# In[39]:


""" Saving the aligned structures """
from Bio.PDB import PDBIO, PDBParser, Superimposer

def save_superimposed_pdb(
    pdb_fixed: str,
    pdb_moving: str,
    out_moving_pdb: str,
    chain_fixed: str = "A",
    chain_moving: str = "A",
):

    parser = PDBParser(QUIET=True)
    struct_fixed = parser.get_structure("fixed", pdb_fixed)
    struct_moving = parser.get_structure("moving", pdb_moving)

    atoms_fixed = [
        res["CA"]
        for res in struct_fixed[0][chain_fixed]
        if res.id[0] == " " and "CA" in res
    ]
    atoms_moving = [
        res["CA"]
        for res in struct_moving[0][chain_moving]
        if res.id[0] == " " and "CA" in res
    ]

    assert len(atoms_fixed) == len(atoms_moving) and len(atoms_fixed) > 0
    sup = Superimposer()
    sup.set_atoms(atoms_fixed, atoms_moving)

    sup.apply(struct_moving.get_atoms())
    io = PDBIO()
    io.set_structure(struct_moving)
    io.save(out_moving_pdb)
    print(f"Saved:{out_moving_pdb} (RMSD: {sup.rms:.6F} Å)")

save_superimposed_pdb("Hs_hb.pdb" , "Ss_hb.pdb", "Ss_hb_aligned.pdb")


# In[ ]:




