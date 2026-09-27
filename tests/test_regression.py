from sic_pvt.kmc.stacking import stacking_site


def test_polytype_stacking_sequences():
    assert "".join(stacking_site("4H", i) for i in range(8)) == "ABACABAC"
    assert "".join(stacking_site("6H", i) for i in range(12)) == "ABCACBABCACB"
    assert "".join(stacking_site("3C", i) for i in range(6)) == "ABCABC"
