import numpy as np
import pytest

import astropy.units as u
from astropy.io import fits
from astropy.nddata import InverseVariance, StdDevUncertainty, VarianceUncertainty
from astropy.table import Table
from astropy.tests.helper import quantity_allclose

from specutils import Spectrum


@pytest.mark.parametrize(
    "uncertainty",
    [StdDevUncertainty, VarianceUncertainty, InverseVariance],
)
def test_generic_ecsv_writer(tmp_path, uncertainty):
    spectral_axis = np.linspace(4000, 5000, 11) * u.AA
    flux = np.linspace(1, 2, spectral_axis.size) * u.Jy
    stddev = np.linspace(100, 200, spectral_axis.size) * u.mJy

    if uncertainty is StdDevUncertainty:
        unc = uncertainty(stddev)
    elif uncertainty is VarianceUncertainty:
        unc = uncertainty(stddev**2)
    else:
        unc = uncertainty(stddev**-2)

    mask = np.zeros(flux.shape, dtype=bool)
    mask[3] = True
    header = fits.Header({"OBJECT": "test target"})
    spectrum = Spectrum(
        spectral_axis=spectral_axis,
        flux=flux,
        uncertainty=unc,
        mask=mask,
        meta={"header": header},
    )

    path = tmp_path / "spectrum.ecsv"
    spectrum.write(path)

    result = Spectrum.read(path)
    assert quantity_allclose(result.spectral_axis, spectrum.spectral_axis)
    assert quantity_allclose(result.flux, spectrum.flux)
    expected_uncertainty = (
        spectrum.uncertainty
        .represent_as(StdDevUncertainty)
        .quantity
        .to(flux.unit)
    )
    assert quantity_allclose(result.uncertainty.quantity, expected_uncertainty)
    assert np.array_equal(result.mask, spectrum.mask)
    assert result.meta["header"]["OBJECT"] == "test target"

    with pytest.raises(OSError, match="already exists"):
        spectrum.write(path, format="ECSV")
    spectrum.write(path, format="ECSV", overwrite=True)


@pytest.mark.parametrize("spectral_axis_index, spatial_shape", [
    (0, (2, 3)), (1, (2, 3)), (2, (2, 3)),
    (0, (2, 5)), (1, (2, 5)), (2, (2, 5)),
    (1, (2, 4)),
])
@pytest.mark.parametrize("use_column_mapping", [False, True])
def test_generic_ecsv_writer_multidimensional(tmp_path, spectral_axis_index,
                                             spatial_shape, use_column_mapping):
    spectral_axis = np.linspace(4000, 5000, 5) * u.AA
    shape = (*spatial_shape, spectral_axis.size)
    values = np.arange(np.prod(shape)).reshape(shape)
    flux = values * u.Jy
    uncertainty = (values + 1) * 0.01 * u.Jy
    mask = (values % 7 == 1).astype(np.uint16)

    spectrum = Spectrum(
        spectral_axis=spectral_axis,
        flux=np.moveaxis(flux, -1, spectral_axis_index),
        uncertainty=StdDevUncertainty(np.moveaxis(uncertainty, -1, spectral_axis_index)),
        mask=np.moveaxis(mask, -1, spectral_axis_index),
        spectral_axis_index=spectral_axis_index,
        meta={"header": {"OBJECT": "test target"}},
    )
    path = tmp_path / "multidimensional.ecsv"
    spectrum.write(path)

    table = Table.read(path, format="ascii.ecsv")
    assert len(table) == spectral_axis.size
    assert np.array_equal(table["flux"], flux.value.T)
    assert table.meta == {"OBJECT": "test target"}

    if use_column_mapping:
        column_mapping = {name: (name, None) for name in table.colnames}
        result = Spectrum.read(path, column_mapping=column_mapping)
    else:
        result = Spectrum.read(path)
    assert result.spectral_axis_index == 2
    assert result.flux.shape == shape
    assert result.uncertainty.array.shape == shape
    assert result.mask.shape == shape
    assert quantity_allclose(result.spectral_axis, spectrum.spectral_axis)
    assert quantity_allclose(result.flux, flux)
    assert quantity_allclose(result.uncertainty.quantity, uncertainty)
    assert np.array_equal(result.mask, mask)
    assert result.meta["header"] == {"OBJECT": "test target"}
