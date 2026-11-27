"""Deterministic finite proof tasks, with recovery from a terminated worker."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from multiprocessing import get_context


def exact_map(function, jobs, workers):
    """Return every exact result in order, recomputing unfinished tasks after a worker exit."""
    jobs = list(jobs)
    missing = set(range(len(jobs)))
    results = [None] * len(jobs)
    while missing and workers > 1:
        try:
            with ProcessPoolExecutor(
                max_workers=workers, mp_context=get_context("spawn")
            ) as pool:
                futures = {pool.submit(function, jobs[i]): i for i in missing}
                for future in as_completed(futures):
                    i = futures[future]
                    results[i] = future.result()
                    missing.remove(i)
        except BrokenProcessPool:
            workers = max(1, workers // 2)
    for i in sorted(missing):
        results[i] = function(jobs[i])
    return results
