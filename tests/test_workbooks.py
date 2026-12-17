"""Exercise partial XLSX downloads without any GEO traffic or private files."""

from io import BytesIO
from unittest.mock import patch
from zipfile import ZipFile

import pytest
from openpyxl import Workbook
from openpyxl.xml.constants import SHEET_MAIN_NS

from app import main as app
from siftgeo.workbooks import SharedStrings

checker = app.supp_file_checker


def workbook_with_shared_strings():
    # Store the unused tail uncompressed so it exceeds the HTTP preview budget.
    book = Workbook()
    book.active.append(["gene_id", "AB_Read_Count", "AB_TPM"])
    book.active.append(["ENSG001", 15, 1.5])
    original, result = BytesIO(), BytesIO()
    book.save(original)
    with ZipFile(original) as src, ZipFile(result, "w") as dest:
        for name in src.namelist():
            data = src.read(name)
            if name == "[Content_Types].xml":
                data = data.replace(
                    b"</Types>",
                    b'<Override PartName="/xl/sharedStrings.xml" '
                    b'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sharedStrings+xml"/>'
                    b"</Types>",
                )
            if name == "xl/worksheets/sheet1.xml":
                for index, label in enumerate(["AB_TPM", "gene_id", "AB_Read_Count", "ENSG001"]):
                    data = data.replace(
                        f't="inlineStr"><is><t>{label}</t></is>'.encode(),
                        f't="s"><v>{index}</v>'.encode(),
                    )
                assert b"inlineStr" not in data
            dest.writestr(name, data)
        tail = b"<si><t>unused annotation</t></si>" * 150_000
        dest.writestr(
            "xl/sharedStrings.xml",
            f'<sst xmlns="{SHEET_MAIN_NS}">'.encode()
            + b"<si><t>AB_TPM</t></si><si><t>gene_id</t></si>"
            + b"<si><r><t>AB_Read</t></r><r><t>_Count</t></r></si><si><t>ENSG001</t></si>"
            + tail
            + b"</sst>",
        )
    return result.getvalue()


def test_workbook_fetches_only_required_ranges_and_reuses_string_indexes():
    data = workbook_with_shared_strings()
    assert len(data) > checker.PREVIEW_BYTES

    def read(_, pace, *, byte_range):
        start, end = byte_range
        block = BytesIO(data[start : end + 1])
        block.headers = {"Content-Range": f"bytes {start}-{end}/{len(data)}"}
        block.getcode = lambda: 206
        return block

    reader = checker.GEOZipReader("https://example.invalid/book.xlsx", None, len(data))
    with patch.object(checker, "open_download", side_effect=read) as fetch:
        result = checker.inspect_workbook_counts(reader, documented_nonraw=True, require_raw_column=True)
    assert result.available and result.columns == ("AB_Read_Count",)
    assert result.feature_level == "gene"
    assert fetch.call_count <= 4
    assert reader.remaining >= checker.PREVIEW_BYTES - 4 * checker.ZIP_BLOCK_BYTES


def test_out_of_range_and_corrupt_string_references_do_not_yield_counts():
    xml = f'<sst xmlns="{SHEET_MAIN_NS}"><si><t>A</t></si><si><t>B</t></si></sst>'
    table = SharedStrings(BytesIO(xml.encode()))
    assert (table[1], table[0], table[1]) == ("B", "A", "B")
    for bad_index in (-1, 2):
        with pytest.raises(ValueError, match="shared string"):
            table[bad_index]
    data = workbook_with_shared_strings()
    reader = checker.GEOZipReader("https://example.invalid/book.xlsx", None, len(data))
    reader.remaining = 0
    result = checker.inspect_workbook_counts(reader)
    assert result.available is None
    assert "inspection limit" in result.detail
