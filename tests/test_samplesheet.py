"""Unit tests for the sample sheet parser:  python -m pytest tests/"""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from samplesheet import read_sample_sheet, SampleSheetError, split_barcode  # noqa: E402

SHEETS = os.path.join(ROOT, 'test', 'sheets')


def test_example_sheet():
    s = read_sample_sheet(os.path.join(ROOT, 'input', 'Sample_info_iCLIP.example.txt'))
    assert [x.name for x in s.samples] == ['WT_UV_1', 'WT_UV_2', 'WT_noUV_1']
    assert (s.umi1_length, s.barcode_length, s.umi2_length) == (5, 6, 4)
    assert s.trimmed_read_length == 135
    assert s.conditions.keys() == {'WT_UV', 'WT_noUV'}
    # Only conditions with samples marked Y get a PureCLIP run
    assert list(s.pureclip_groups) == ['WT_UV']


def test_test_sheet():
    s = read_sample_sheet(os.path.join(ROOT, 'test', 'Sample_info_test.txt'))
    assert [x.uv for x in s.samples] == [True, False]
    assert list(s.pureclip_groups) == ['L8_LED60']


def test_condition_column_and_empty_peak_column():
    s = read_sample_sheet(os.path.join(SHEETS, 'condition_column.txt'))
    assert [x.condition for x in s.samples] == ['WT', 'WT', 'noUV']
    # Column empty for every sample: all conditions are used, plus all_UV
    assert set(s.pureclip_groups) == {'WT', 'noUV'}


@pytest.mark.parametrize('sheet, message', [
    ('bad_extension.txt', 'does not end in'),
    ('bad_treatment.txt', 'not understood'),
    ('empty_sample_name.txt', 'empty "Sample name"'),
    ('name_clash.txt', 'same job name'),
    ('mixed_barcode_layout.txt', 'same layout'),
])
def test_bad_sheets(sheet, message):
    with pytest.raises(SampleSheetError, match=message):
        read_sample_sheet(os.path.join(SHEETS, sheet))


def test_split_barcode():
    assert split_barcode('NNNNNTGGTCANNNN') == (5, 6, 4)
    with pytest.raises(SampleSheetError):
        split_barcode('NNNNXTGGNNN')
