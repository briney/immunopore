"""Parallelization utilities with thread budget management."""

from __future__ import annotations

import threading
from collections.abc import Callable, Generator
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from typing import Any, TypeVar

T = TypeVar("T")
R = TypeVar("R")


class ThreadBudget:
    """Manage thread allocation across concurrent tasks to avoid oversubscription."""

    def __init__(self, total_threads: int) -> None:
        self._semaphore = threading.Semaphore(total_threads)
        self.total = total_threads
        self._lock = threading.Lock()
        self._allocated = 0

    @contextmanager
    def allocate(self, n: int) -> Generator[int, None, None]:
        """Reserve n threads for a task.

        Args:
            n: Number of threads to reserve.

        Yields:
            The number of threads allocated.
        """
        acquired = min(n, self.total)
        for _ in range(acquired):
            self._semaphore.acquire()
        with self._lock:
            self._allocated += acquired
        try:
            yield acquired
        finally:
            with self._lock:
                self._allocated -= acquired
            for _ in range(acquired):
                self._semaphore.release()

    @property
    def available(self) -> int:
        """Number of threads currently available."""
        with self._lock:
            return self.total - self._allocated


def parallel_map(
    fn: Callable[..., R],
    items: list[Any],
    *,
    max_workers: int | None = None,
    budget: ThreadBudget | None = None,
    threads_per_task: int = 1,
) -> list[R]:
    """Execute fn over items in parallel with optional thread budget.

    Args:
        fn: Function to call for each item. Must accept a single argument.
        items: List of arguments to map over.
        max_workers: Maximum number of parallel workers.
        budget: Thread budget for managing oversubscription.
        threads_per_task: Threads each task will use (for budget accounting).

    Returns:
        List of results in the same order as items.
    """
    if not items:
        return []

    if max_workers is None:
        if budget is not None:
            max_workers = max(1, budget.total // threads_per_task)
        else:
            max_workers = min(len(items), 4)

    results: list[R | None] = [None] * len(items)
    errors: list[Exception] = []

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_idx = {}
        for idx, item in enumerate(items):
            future = executor.submit(fn, item)
            future_to_idx[future] = idx

        for future in as_completed(future_to_idx):
            idx = future_to_idx[future]
            try:
                results[idx] = future.result()
            except Exception as e:
                errors.append(e)

    if errors:
        raise ExceptionGroup("Parallel execution errors", errors)

    return results  # type: ignore[return-value]
