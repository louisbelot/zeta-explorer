import numpy as np
import pytest

from zeta_explorer.odlyzko import Table, compare, main, parse

HEAD = """Values of gamma - 1370919909931995300000, where gamma runs over the heights
of the zeros of the Riemann zeta numbered 10^22 + 1 through 10^22 + 10^4.
Thus zero # 10^22 + 1 is actually

      1/2 + i * 1,370,919,909,931,995,308,226.68016095...

Values are not guaranteed, and are probably accurate to within 10^(-6).


   8226.68016095
   8226.77659152
   8226.94593324
"""

TRILLION = [1.8475231278, 2.3623669687, 2.6816309165, 2.8619899438, 3.1576654790]


def test_parse_header_and_values():
    t = parse(HEAD)
    assert t.first == 10**22 + 1
    assert t.base == 1370919909931995300000
    assert t.offsets.tolist() == [8226.68016095, 8226.77659152, 8226.94593324]


def test_parse_rejects_other_text():
    with pytest.raises(ValueError):
        parse("1.5\n2.5\n")


def test_compare_near_the_trillionth():
    r = compare(Table(10**12 + 1, 267653395647, np.array(TRILLION)))
    assert len(r["diff"]) == 5
    assert r["max"] < 5e-9
    assert r["terms"] == 206393


def test_main_prints_summary(tmp_path, capsys):
    path = tmp_path / "zeros2"
    lines = "\n".join(f"   {v:.8f}" for v in TRILLION)
    path.write_text(f"gamma - 267653395647, zeros numbered 10^12 + 1 on\n\n{lines}\n")
    main([str(path)])
    out = capsys.readouterr().out
    assert "zeros 1,000,000,000,001 to 1,000,000,000,005" in out
    assert "max |ours - table|" in out
