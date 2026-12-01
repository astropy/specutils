from abc import ABC, abstractmethod

import numpy as np
from astropy.nddata import VarianceUncertainty, InverseVariance
from astropy.units import Quantity
from scipy.interpolate import CubicSpline

from ..spectra import Spectrum, SpectralAxis

__all__ = ['ResamplerBase', 'FluxConservingResampler',
           'LinearInterpolatedResampler', 'SplineInterpolatedResampler']


class ResamplerBase(ABC):
    """
    Base class for resample classes.  The algorithms and needs for difference
    resamples will vary quite a bit, so this class is relatively sparse.

    Parameters
    ----------
    extrapolation_treatment : str
        What to do when resampling off the edge of the spectrum.  Can be
        ``'nan_fill'`` to have points beyond the edges by set to NaN,
        ``'zero_fill'`` to set thoe points to zero, or ``'truncate'`` to
        truncate any non-overlapping bins of the spectrum.
    """
    def __init__(self, extrapolation_treatment='nan_fill'):
        if extrapolation_treatment not in ('nan_fill', 'zero_fill', 'truncate'):
            raise ValueError('invalid extrapolation_treatment value: ' + str(extrapolation_treatment))
        self.extrapolation_treatment = extrapolation_treatment

    def __call__(self, orig_spectrum, fin_spec_axis):
        """
        Return the resulting `~specutils.Spectrum` of the resampling.
        """
        return self.resample1d(orig_spectrum, fin_spec_axis)

    @abstractmethod
    def resample1d(self, orig_spectrum, fin_spec_axis):
        """
        Workhorse method that will return the resampled Spectrum
        object.
        """
        return NotImplemented


class FluxConservingResampler(ResamplerBase):

    """
    This resampling algorithm conserves overall integrated flux (as opposed to
    flux density).
    Algorithm based on the equations documented in the following paper:
    https://ui.adsabs.harvard.edu/abs/2017arXiv170505165C/abstract

    Parameters
    ----------
    extrapolation_treatment : str
        What to do when resampling off the edge of the spectrum.  Can be
        ``'nan_fill'`` to have points beyond the edges by set to NaN,
        ``'zero_fill'`` to set those points to zero, or ``'truncate'`` to
        truncate any non-overlapping bins of the spectrum.

    Examples
    --------

    To resample an input spectrum to a user specified spectral grid using
    a flux conserving algorithm:

    >>> import numpy as np
    >>> import astropy.units as u
    >>> from specutils import Spectrum
    >>> from specutils.manipulation import FluxConservingResampler
    >>> input_spectra = Spectrum(
    ...     flux=np.array([1, 3, 7, 6, 20]) * u.mJy,
    ...     spectral_axis=np.array([2, 4, 12, 16, 20]) * u.nm)
    >>> resample_grid = [1, 5, 9, 13, 14, 17, 21, 22, 23]  *u.nm
    >>> fluxc_resample = FluxConservingResampler()
    >>> fluxc_resample(input_spectra, resample_grid)  # doctest: +FLOAT_CMP
    <Spectrum(flux=<Quantity [ 1.  ,  3.  ,  6.  ,  7.  ,  6.25, 10.  , 20.  ,   nan,   nan] mJy> (shape=(9,), mean=7.60714 mJy); spectral_axis=<SpectralAxis [ 1.  5.  9. ... 21. 22. 23.] nm> (length=9))>

    """

    def _fluxc_resample(self, input_bin_centers, output_bin_centers,
                        input_bin_fluxes, errs):
        """
        Resample ``input_bin_fluxes`` and (optionally) ``errs`` from
        ``input_bin_centers`` to ``output_bin_centers``.

        Parameters
        ----------
        input_bin_centers : `~specutils.SpectralAxis`
            `~specutils.SpectralAxis` object, with input bin centers.
        output_bin_centers : `~specutils.SpectralAxis`
            `~specutils.SpectralAxis` object, with input bin centers.
        input_bin_fluxes : Quantity
            Quantity array of flux values.
        errs : `~astropy.nddata.Variance` object, or None
            Variance array of errors corresponding to input bin fluxes. If None,
            error resampling is not performed.

        Returns
        -------
       (output_fluxes, output_errs)
            A tuple containing plain numpy arrays of the resampled fluxes and
            errors (if available).
        """

        fill_val = np.nan  # bin_edges=nan_fill case
        if self.extrapolation_treatment == 'zero_fill':
            fill_val = 0.0

        # get bin edges from centers
        input_bin_edges = input_bin_centers.bin_edges.value
        output_bin_edges = output_bin_centers.bin_edges.value

        # The overlap sweep walks both grids in increasing coordinate order.
        if input_bin_edges[0] > input_bin_edges[-1]:
            input_bin_edges = input_bin_edges[::-1]
            input_bin_fluxes = input_bin_fluxes[..., ::-1]
            if errs is not None:
                errs = errs[..., ::-1]
        reverse_output = output_bin_edges[0] > output_bin_edges[-1]
        if reverse_output:
            output_bin_edges = output_bin_edges[::-1]

        output_shape = input_bin_fluxes.shape[:-1] + (len(output_bin_centers),)
        output_fluxes = np.full(output_shape, fill_val) * input_bin_fluxes.unit
        output_errs = None if errs is None else np.full(output_shape, fill_val)

        # Retain the existing boundary convention: visit a bin when its right
        # edge is above the input minimum and no higher than the input maximum.
        first_out, stop_out = np.searchsorted(output_bin_edges[1:],
                                              input_bin_edges[[0, -1]], side="right")
        if first_out < stop_out:
            idx_last_overlapping_bin = np.searchsorted(input_bin_edges[1:],
                                                       output_bin_edges[first_out], side="right")
        for i in range(first_out, stop_out):
            bin_start, bin_stop = output_bin_edges[i], output_bin_edges[i+1]

            # the first at least partially overlapping bin was determined in the
            # last iteration (or by the initial clipping, if i=0)
            first_bin = idx_last_overlapping_bin

            # keep checking bins, starting at the one after we know overlaps first,
            # and stop when the back edge of an input bin overlaps the front
            # edge of this output bin.
            while input_bin_edges[idx_last_overlapping_bin + 1] < bin_stop:
                idx_last_overlapping_bin += 1

            # if the front edge of the last overlapping bin terminates in this
            # output bin, don't check it next time
            final_bin = idx_last_overlapping_bin

            if input_bin_edges[idx_last_overlapping_bin + 1] <= bin_stop:
                idx_last_overlapping_bin = idx_last_overlapping_bin + 1

            # now, calculate fluxes and errors

            # if only one input bin covers this output bin
            # flux_j=p_ij*w_i*f_i/p_ij*w_i = f_i - f_j=f_i, err_j=err_i
            if final_bin == first_bin:
                output_fluxes[..., i] = input_bin_fluxes[..., first_bin]
                if errs is not None:
                    output_errs[..., i] = errs[..., first_bin]

            # otherwise, figure out the contribution from each overlapping
            # input bin to calculate the final flux in the output bin.
            else:
                first_edges = input_bin_edges[first_bin:final_bin+1]
                second_edges = input_bin_edges[first_bin+1:final_bin+2]
                p_ij = second_edges - first_edges
                p_ij[0] = second_edges[0] - bin_start
                p_ij[-1] = bin_stop - first_edges[-1]

                sum_pij = np.sum(p_ij)

                bins = slice(first_bin, final_bin + 1)
                output_fluxes[..., i] = np.sum(input_bin_fluxes[..., bins] * p_ij, axis=-1) / sum_pij
                if errs is not None:
                    output_errs[..., i] = np.sum(errs[..., bins] * p_ij**2, axis=-1) / sum_pij**2

        if reverse_output:
            output_fluxes = output_fluxes[..., ::-1]
            if errs is not None:
                output_errs = output_errs[..., ::-1]
        if errs is not None:
            output_errs = InverseVariance(np.reciprocal(output_errs))

        return (output_fluxes, output_errs)

    def resample1d(self, orig_spectrum, fin_spec_axis):
        """
        Create a re-sampling matrix to be used in re-sampling spectra in a way
        that conserves flux. If an uncertainty is present in the input spectra
        it will be propagated through to the final resampled output spectra
        as an InverseVariance uncertainty.

        Parameters
        ----------
        orig_spectrum : `~specutils.Spectrum`
            The original 1D spectrum.
        fin_spec_axis :  Quantity
            The desired spectral axis array.

        Returns
        -------
        resampled_spectrum : `~specutils.Spectrum`
            An output spectrum containing the resampled `~specutils.Spectrum`
        """

        if isinstance(fin_spec_axis, Quantity):
            if orig_spectrum.spectral_axis.unit != fin_spec_axis.unit:
                raise ValueError("Original spectrum spectral axis grid and new"
                                 "spectral axis grid must have the same units.")

        if not isinstance(fin_spec_axis, SpectralAxis):
            fin_spec_axis = SpectralAxis(fin_spec_axis)

        # Get provided uncertainty into variance
        if orig_spectrum.uncertainty is not None:
            pixel_uncer = orig_spectrum.uncertainty.represent_as(VarianceUncertainty).array
        else:
            pixel_uncer = None

        # convert unit
        orig_axis_in_fin = orig_spectrum.spectral_axis
        if orig_axis_in_fin.unit != fin_spec_axis.unit:
            orig_axis_in_fin = orig_axis_in_fin.to(fin_spec_axis.unit)

        # Apply the overlap weights only along the declared spectral axis.
        axis = orig_spectrum.spectral_axis_index
        flux = np.moveaxis(orig_spectrum.flux, axis, -1)
        if pixel_uncer is not None:
            pixel_uncer = np.moveaxis(pixel_uncer, axis, -1)
        output_fluxes, new_errs = self._fluxc_resample(orig_axis_in_fin, fin_spec_axis,
                                                      flux, pixel_uncer)

        if self.extrapolation_treatment == 'truncate':
            # All spatial positions share the same output wavelength grid.
            spatial_axes = tuple(range(output_fluxes.ndim - 1))
            keep = np.any(~np.isnan(output_fluxes), axis=spatial_axes)
            if not np.all(keep):
                # Preserve explicit boundaries when trimming a contiguous grid.
                idx = np.flatnonzero(keep)
                if (idx.size and hasattr(fin_spec_axis, '_bin_edges') and
                        idx[-1] - idx[0] + 1 == idx.size):
                    edges = fin_spec_axis.bin_edges[idx[0]:idx[-1] + 2]
                    fin_spec_axis = SpectralAxis(edges, bin_specification="edges")
                else:
                    fin_spec_axis = fin_spec_axis[keep]
            output_fluxes = output_fluxes[..., keep]
            if new_errs is not None:
                new_errs = new_errs[..., keep]

        output_fluxes = np.moveaxis(output_fluxes, -1, axis)
        if new_errs is not None:
            new_errs = InverseVariance(np.moveaxis(new_errs.array, -1, axis))

        return Spectrum(flux=output_fluxes, spectral_axis=fin_spec_axis,
                        uncertainty=new_errs, spectral_axis_index=axis)


class LinearInterpolatedResampler(ResamplerBase):
    """
    Resample a spectrum onto a new ``spectral_axis`` using linear interpolation.

    Parameters
    ----------
    extrapolation_treatment : str
        What to do when resampling off the edge of the spectrum.  Can be
        ``'nan_fill'`` to have points beyond the edges by set to NaN,
        ``'zero_fill'`` to set those points to zero, or ``'truncate'`` to
        truncate any non-overlapping bins of the spectrum.

    Examples
    --------

    To resample an input spectrum to a user specified dispersion grid using
    linear interpolation:

    >>> import numpy as np
    >>> import astropy.units as u
    >>> from specutils import Spectrum
    >>> from specutils.manipulation import LinearInterpolatedResampler
    >>> input_spectra = Spectrum(
    ...     flux=np.array([1, 3, 7, 6, 20]) * u.mJy,
    ...     spectral_axis=np.array([2, 4, 12, 16, 20]) * u.nm)
    >>> resample_grid = [1, 5, 9, 13, 14, 17, 21, 22, 23] * u.nm
    >>> fluxc_resample = LinearInterpolatedResampler()
    >>> fluxc_resample(input_spectra, resample_grid)  # doctest: +FLOAT_CMP
    <Spectrum(flux=<Quantity [ nan, 3.5 , 5.5 , 6.75, 6.5 , 9.5 ,  nan,  nan,  nan] mJy> (shape=(9,), mean=6.35000 mJy); spectral_axis=<SpectralAxis [ 1.  5.  9. ... 21. 22. 23.] nm> (length=9))>

    """
    def __init__(self, extrapolation_treatment='nan_fill'):
        super().__init__(extrapolation_treatment)

    def resample1d(self, orig_spectrum, fin_spec_axis):
        """
        Call interpolation, repackage new spectra


        Parameters
        ----------
        orig_spectrum : `~specutils.Spectrum`
            The original 1D spectrum.
        fin_spec_axis : ndarray
            The desired spectral axis array.

        Returns
        -------
        resample_spectrum : `~specutils.Spectrum`
            An output spectrum containing the resampled `~specutils.Spectrum`
        """

        fill_val = np.nan  # bin_edges=nan_fill case
        if self.extrapolation_treatment == 'zero_fill':
            fill_val = 0

        orig_axis_in_fin = orig_spectrum.spectral_axis.to(fin_spec_axis.unit)

        out_flux_arr = np.interp(fin_spec_axis.value, orig_axis_in_fin.value,
                                 orig_spectrum.flux.value, left=fill_val, right=fill_val)
        out_flux = Quantity(out_flux_arr, unit=orig_spectrum.flux.unit)

        new_unc = None
        if orig_spectrum.uncertainty is not None:
            out_unc_arr = np.interp(fin_spec_axis.value, orig_axis_in_fin.value,
                                    orig_spectrum.uncertainty.array,
                                    left=fill_val, right=fill_val)
            new_unc = orig_spectrum.uncertainty.__class__(array=out_unc_arr,
                                                          unit=orig_spectrum.unit)

        if self.extrapolation_treatment == 'truncate':
            fin_spec_axis = fin_spec_axis[np.where(~np.isnan(out_flux))]
            if new_unc is not None:
                new_unc = new_unc[np.where(~np.isnan(out_flux))]
            out_flux = out_flux[np.where(~np.isnan(out_flux))]

        return Spectrum(spectral_axis=fin_spec_axis,
                          flux=out_flux,
                          uncertainty=new_unc,
                          spectral_axis_index = orig_spectrum.spectral_axis_index)


class SplineInterpolatedResampler(ResamplerBase):
    """
    This resample algorithim uses a cubic spline interpolator. Any uncertainty
    is also interpolated using an identical spline.


    Parameters
    ----------
    extrapolation_treatment : str
        What to do when resampling off the edge of the spectrum.  Can be
        ``'nan_fill'`` to have points beyond the edges by set to NaN,
        ``'zero_fill'`` to set those points to zero, or ``'truncate'`` to
        truncate any non-overlapping bins of the spectrum. Any other value will
        have the spline interpolate beyond the edges of the original data.

    Examples
    --------

    To resample an input spectrum to a user specified spectral axis grid using
    a cubic spline interpolator:

    >>> import numpy as np
    >>> import astropy.units as u
    >>> from specutils import Spectrum
    >>> from specutils.manipulation import SplineInterpolatedResampler
    >>> input_spectra = Spectrum(
    ...     flux=np.array([1, 3, 7, 6, 20]) * u.mJy,
    ...     spectral_axis=np.array([2, 4, 12, 16, 20]) * u.nm)
    >>> resample_grid = [1, 5, 9, 13, 14, 17, 21, 22, 23] * u.nm
    >>> fluxc_resample = SplineInterpolatedResampler()
    >>> fluxc_resample(input_spectra, resample_grid)  # doctest: +FLOAT_CMP
    <Spectrum(flux=<Quantity [       nan, 3.98808594, 6.94042969, 6.45869141, 5.89921875,
               7.29736328,        nan,        nan,        nan] mJy> (shape=(9,), mean=6.11676 mJy); spectral_axis=<SpectralAxis [ 1.  5.  9. ... 21. 22. 23.] nm> (length=9))>

    """
    def __init__(self, extrapolation_treatment='nan_fill'):
        super().__init__(extrapolation_treatment)

    def resample1d(self, orig_spectrum, fin_spec_axis):
        """
        Call interpolation, repackage new spectra


        Parameters
        ----------
        orig_spectrum : `~specutils.Spectrum`
            The original 1D spectrum.
        fin_spec_axis : Quantity
            The desired spectral axis array.

        Returns
        -------
        resample_spectrum : `~specutils.Spectrum`
            An output spectrum containing the resampled `~specutils.Spectrum`
        """
        orig_axis_in_new = orig_spectrum.spectral_axis.to(fin_spec_axis.unit)
        flux_spline = CubicSpline(orig_axis_in_new.value, orig_spectrum.flux.value,
                                  extrapolate=self.extrapolation_treatment not in ('nan_fill',
                                                                                   'zero_fill',
                                                                                   'truncate'))
        out_flux_val = flux_spline(fin_spec_axis.value)

        new_unc = None
        if orig_spectrum.uncertainty is not None:
            unc_spline = CubicSpline(orig_axis_in_new.value, orig_spectrum.uncertainty.array,
                                     extrapolate=self.extrapolation_treatment not in ('nan_fill',
                                                                                      'zero_fill',
                                                                                      'truncate'))
            out_unc_val = unc_spline(fin_spec_axis.value)
            new_unc = orig_spectrum.uncertainty.__class__(array=out_unc_val, unit=orig_spectrum.unit)

        fill_val = np.nan
        if self.extrapolation_treatment == 'zero_fill':
            fill_val = 0

        orig_edges = orig_axis_in_new.bin_edges
        off_edges = (fin_spec_axis < np.min(orig_edges)) | (np.max(orig_edges) < fin_spec_axis)
        out_flux_val[off_edges] = fill_val
        if new_unc is not None:
            new_unc.array[off_edges] = fill_val

        if self.extrapolation_treatment == 'truncate':
            fin_spec_axis = fin_spec_axis[np.where(~np.isnan(out_flux_val))]
            if new_unc is not None:
                new_unc = new_unc[np.where(~np.isnan(out_flux_val))]
            out_flux_val = out_flux_val[np.where(~np.isnan(out_flux_val))]

        return Spectrum(spectral_axis=fin_spec_axis,
                          flux=out_flux_val*orig_spectrum.flux.unit,
                          uncertainty=new_unc,
                          spectral_axis_index = orig_spectrum.spectral_axis_index)
