import pandas as pd
from ribozyme_cleavage.data import iter_workbooks, read_sheet


def test_read_sheet(tmp_path):
    path = tmp_path / "test.xlsx"
    expected = pd.DataFrame({"Ct": [20, 21]})
    expected.to_excel(path, sheet_name="Results", index=False)
    assert list(iter_workbooks(tmp_path)) == [path]
    pd.testing.assert_frame_equal(read_sheet(path), expected)
