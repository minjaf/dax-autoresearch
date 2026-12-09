"""Centered-cosine templates and block predictions prepared by the E01 worker. Outcome genes never enter the classifier."""
import numpy as np

OUTCOME_GENES = {
    "nr0b1", "gk", "sox9", "wnt4", "amh", "star", "cyp11a1", "cyp17a1",
    "hsd3b1", "ptgds", "vnn1", "cyp26b1", "stra8", "insl3", "nos2", "rec8",
    "sycp3", "hsd17b3", "nanos2", "nr5a1", "cyp11b1", "arb", "ar", "cyp19a1",
}

def row_profile(matrix):
    """Center and L2-normalize each cell across the shared feature set."""
    matrix = np.asarray(matrix, dtype=np.float64)
    matrix = matrix - matrix.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    return matrix / np.maximum(norms, 1e-12)


def templates(ref_values, ref_labels, indices):
    labels = sorted(set(ref_labels))
    selected = ref_values[:, indices]
    prof = row_profile(selected)
    centroids = []
    for label in labels:
        rows = prof[ref_labels == label]
        centroid = rows.mean(axis=0)
        centroid /= max(np.linalg.norm(centroid), 1e-12)
        centroids.append(centroid)
    return labels, np.vstack(centroids)


def cosine_scores(query, centroids, indices, block_size):
    scores = np.empty((query.shape[0], centroids.shape[0]), dtype=np.float32)
    for start in range(0, query.shape[0], block_size):
        stop = min(start + block_size, query.shape[0])
        block = query[start:stop, :][:, indices].toarray()
        scores[start:stop] = (row_profile(block) @ centroids.T).astype(np.float32)
    return scores


