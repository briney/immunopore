"""Tests for parallelization utilities."""

from __future__ import annotations

import time

from immunopore.utils.parallel import ThreadBudget, parallel_map


class TestThreadBudget:
    def test_initial_state(self) -> None:
        budget = ThreadBudget(8)
        assert budget.total == 8
        assert budget.available == 8

    def test_allocate_and_release(self) -> None:
        budget = ThreadBudget(8)
        with budget.allocate(4) as n:
            assert n == 4
            assert budget.available == 4
        assert budget.available == 8

    def test_allocate_more_than_total(self) -> None:
        budget = ThreadBudget(4)
        with budget.allocate(10) as n:
            # Should cap at total
            assert n == 4


class TestParallelMap:
    def test_basic_parallel_map(self) -> None:
        def square(x: int) -> int:
            return x * x

        results = parallel_map(square, [1, 2, 3, 4, 5], max_workers=2)
        assert results == [1, 4, 9, 16, 25]

    def test_empty_items(self) -> None:
        results = parallel_map(lambda x: x, [])
        assert results == []

    def test_preserves_order(self) -> None:
        def identity(x: int) -> int:
            return x

        items = list(range(20))
        results = parallel_map(identity, items, max_workers=4)
        assert results == items

    def test_error_propagation(self) -> None:
        def fail(x: int) -> int:
            raise ValueError("test error")

        import pytest

        with pytest.raises(ExceptionGroup):
            parallel_map(fail, [1, 2, 3], max_workers=2)
