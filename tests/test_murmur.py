import pytest

from zeta_explorer.hecke import hurwitz
from zeta_explorer.murmur import (
    hurwitz_table,
)


def test_hurwitz_table_matches_form_count():
    H = hurwitz_table(2500)
    assert all(H[n] == pytest.approx(float(hurwitz(n)), abs=1e-12) for n in range(1, 2501))
