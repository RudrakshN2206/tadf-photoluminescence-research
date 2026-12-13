"""Morgan fingerprint and Tanimoto helpers shared by the pilot diagnostics."""

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

FINGERPRINT = {"type": "Morgan bit vector", "radius": 2, "bits": 2048}


def morgan_fingerprints(smiles):
    generator = GetMorganGenerator(radius=FINGERPRINT["radius"], fpSize=FINGERPRINT["bits"])
    return [generator.GetFingerprint(Chem.MolFromSmiles(value)) for value in smiles]


def similarity_matrix(smiles):
    fingerprints = morgan_fingerprints(smiles)
    return np.array([DataStructs.BulkTanimotoSimilarity(fp, fingerprints) for fp in fingerprints])


def similarity_groups(similarities, threshold):
    return connected_components(csr_matrix(similarities >= threshold), directed=False)
