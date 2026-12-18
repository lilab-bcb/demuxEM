import numpy as np
from pegasusio import UnimodalData
from scipy.sparse import csr_matrix, issparse

from demuxEM.tools import demultiplex, estimate_background_probs


def unidata(modality, barcodes, counts, features):
    return UnimodalData({"barcodekey": barcodes}, {"featurekey": features}, {"counts": csr_matrix(counts, dtype=np.uint32)},
                        {"genome": "GRCh38", "modality": modality}, cur_matrix="counts")


def test_demultiplex_calls():
    # 30 empty droplets with ambient counts; cells: singlet A, doublet A+B, too little signal; c3 has no tags
    empty = np.random.default_rng(0).poisson(1.0, size=(30, 3)) + np.eye(3, dtype=int)[np.arange(30) % 3]
    tags = np.vstack([empty, [[60, 1, 1], [40, 35, 2], [1, 0, 1]]])
    for dense_probs_max_features in (1024, 0):  # posterior stored dense / sparse
        hashing = unidata("hashing", ["e%d" % i for i in range(30)] + ["c0", "c1", "c2"], tags, ["A", "B", "C"])
        rna = unidata("rna", ["c0", "c1", "c2", "c3"], np.ones((4, 1)), ["gene"])
        estimate_background_probs(hashing)
        demultiplex(rna, hashing, min_signal=10.0, n_threads=2, dense_probs_max_features=dense_probs_max_features)
        assert list(rna.obs["demux_type"]) == ["singlet", "doublet", "unknown", "unknown"]
        assert list(rna.obs["assignment"]) == ["A", "A,B", "", ""]
        probs = rna.obsm["raw_probs"]
        assert issparse(probs) == (dense_probs_max_features == 0)
        probs = probs.toarray() if issparse(probs) else probs
        assert probs.shape == (4, 4) and np.allclose(probs.sum(axis=1), 1.0) and list(probs[3]) == [0, 0, 0, 1]
