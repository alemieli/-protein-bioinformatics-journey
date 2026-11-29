## Exercise 6 — Kabsch Algorithm in NumPy and Comparison with Biopython

### Objective
Manually implement the **Kabsch** algorithm in Python (`NumPy`) to calculate the optimal rigid transformation (in-plane rotation with $\det(R) = +1$ and translation) between two sets of atomic coordinates ($C_\alpha$) and validate the result against `Bio.PDB.Superimposer`.

### Methodology and Implementation
1. **Extraction of alpha carbons ($C_\alpha$):** Selection of standard residues (`residue.id[0] == “ ”`) containing the `CA` atom from the target chain (`chain_id=“A”`, `model_id=0`) using `Bio.PDB.PDBParser`.
2. **Centering and covariance matrix:** Subtraction of the centroids from the two sets of coordinates $P$ (moving structure) and $Q$ (reference structure), followed by the calculation of the covariance matrix and singular value decomposition (`np.linalg.svd`).
3. **Exclusion of reflections:** Sign correction using the determinant to ensure a proper rotation matrix ($\det(R) = +1$) and calculation of the Root-Mean-Square Deviation (RMSD).
4. **Exporting the aligned structure:** applying the transformation to the entire mobile structure and saving it to `Ss_hb_aligned.pdb` using `Bio.PDB.PDBIO`.

### Experimental Results (*Homo sapiens* vs *Sus scrofa* — Hemoglobin $\alpha$, chain A)
* **Kabsch RMSD (`NumPy`):** `1.153716 Å`
* **RMSD `Bio.PDB.Superimposer`:** `1.153716 Å`
* **Absolute difference (`|RMSD_Kabsch - RMSD_Biopython|`):** `2.22e-16 Å` (consistent with floating-point machine precision, well below the tolerance threshold of `1e-3 Å`).

### 3D Visualization
The aligned structures (`Hs_hb.pdb` as the reference and `Ss_hb_aligned.pdb` superimposed) were examined in **UCSF ChimeraX** by hiding the solvent, ligands/ions (`FE`, `HEM`, `CYN`), and chains not involved in the comparison to highlight chain `A`.

![Overlay of human (cornflower blue) and porcine (coral) hemoglobin chain A](overlay_hb_chainA.png)
