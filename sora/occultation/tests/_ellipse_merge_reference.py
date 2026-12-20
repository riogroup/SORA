import numpy as np


def _merge_ellipse_results_reference(pool_result):
    """Original list merge and array conversions, for tests and benchmarks."""
    result = [[], [], [], [], [], []]
    for j in range(6):
        for i in range(len(pool_result)):
            for k in pool_result[i][j]:
                result[j].append(k)
    return [np.array(column) for column in result]
