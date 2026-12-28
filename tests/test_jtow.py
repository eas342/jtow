#!/usr/bin/env python

"""Tests for `jtow` package."""

import numpy as np
import pytest
from astropy.io import fits

from jtow import jtow


def test_default_paths(tmp_path, monkeypatch):
    """Use a local exposure with just the headers needed to build the mask."""
    monkeypatch.chdir(tmp_path)
    primary = fits.PrimaryHDU()
    primary.header.update(NOUTPUTS=1, EXP_TYPE='NRC_TSIMAGE',
                          PUPIL='CLEAR', FILTER='F200W')
    sci = fits.ImageHDU(np.zeros((1, 1, 32, 64)), name='SCI')
    sci.header.update(XREF_SCI=32, YREF_SCI=16)
    fits.HDUList([primary, sci]).writeto('sample_uncal.fits')

    obs = jtow.jw()

    assert obs.all_uncal_files == ['sample_uncal.fits']
    assert obs.descrip == 'sample'
    diagnostics = tmp_path / 'proc_files' / 'diagnostics'
    assert (diagnostics / 'sample_roeba_mask.fits').is_file()


def test_no_matching_files(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(FileNotFoundError, match='rawFileSearch') as exc:
        jtow.jw()

    assert '*_uncal.fits' in str(exc.value)
    assert not (tmp_path / 'proc_files').exists()


def test_custom_paths(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    fits.PrimaryHDU().writeto('input.fits')
    config = tmp_path / 'config'
    config.mkdir()
    params = config / 'params.yaml'
    params.write_text('rawFileSearch: input.fits\n'
                      'outputDir: custom\n'
                      'autoROEBAmasks: false\n')

    obs = jtow.jw(paramFile=str(params))

    assert obs.all_uncal_files == ['input.fits']
    assert (tmp_path / 'custom' / 'diagnostics').is_dir()
    assert not (tmp_path / 'proc_files').exists()


def test_custom_search_with_no_matches(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params = {'rawFileSearch': 'missing*.fits', 'outputDir': 'custom'}
    with pytest.raises(FileNotFoundError) as exc:
        jtow.jw(directParam=params)

    assert 'missing*.fits' in str(exc.value)
    assert not (tmp_path / 'custom').exists()
