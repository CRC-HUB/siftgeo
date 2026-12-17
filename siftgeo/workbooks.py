"""Bounded, read-only Excel previews over the existing seekable GEO range reader."""

from contextlib import contextmanager
from xml.etree.ElementTree import iterparse

from openpyxl.cell.text import Text
from openpyxl.reader.excel import ExcelReader
from openpyxl.xml.constants import SHARED_STRINGS, SHEET_MAIN_NS


class SharedStrings:
    """Resolve worksheet string indexes lazily, including repeated and out-of-order references."""

    def __init__(self, stream):
        self.entries = iterparse(stream, events=("end",))
        self.values = []
        self.characters = 0

    def __getitem__(self, index):
        if index < 0:
            raise ValueError("Negative Excel shared string index")
        if index < len(self.values):
            return self.values[index]
        for _, element in self.entries:
            if element.tag != f"{{{SHEET_MAIN_NS}}}si":
                continue
            value = Text.from_tree(element).content.replace("x005F_", "")
            element.clear()
            self.characters += len(value)
            # Also bound the expanded table for highly compressed or sparse inputs.
            if len(self.values) >= 250_000 or self.characters > 16 * 1024 * 1024:
                raise ValueError("Excel shared string preview limit exceeded")
            self.values.append(value)
            if index == len(self.values) - 1:
                return value
        raise ValueError("Missing Excel shared string entry")


class PreviewReader(ExcelReader):
    """Use openpyxl's worksheet, formatting and relationship handling with a lazy string table."""

    string_stream = None

    def read_strings(self):
        part = self.package.find(SHARED_STRINGS)
        if part is not None:
            self.string_stream = self.archive.open(part.PartName.lstrip("/"))
            self.shared_strings = SharedStrings(self.string_stream)


@contextmanager
def preview_workbook(source):
    reader = PreviewReader(source, read_only=True, data_only=True, keep_links=False)
    try:
        reader.read()
        yield reader.wb
    finally:
        if reader.string_stream is not None:
            reader.string_stream.close()
        reader.archive.close()
