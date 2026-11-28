"""Python port of D. M. Boore's EXSIM_DMB (finite-fault stochastic ground-motion simulation, Fortran, 2024-09-25).

The package uses the tested SMSIM port (the smsim package: rng, fft, oscillator, fortran_io, util, filters, reff,
ff_subs, timedomain, tdfilter) for the routines that EXSIM shares with SMSIM and holds the routines that EXSIM adds.
Modules and what each computes:

    params      read_params, get_amps, write_params, Params, create_random_weight: the params file, the
                amplification files and the echo of the parameters
    geometry    subfault depth, moment and distance, random hypocentre, number of pulsing subfaults, site
                coordinates and distance to the fault
    path        quality factor Q(f), geometrical spreading and the path part of the duration of a subfault record
    site        crustal and site amplification by interpolation of a table (amplf)
    source      acceleration Fourier spectrum of a subfault (source_spectra), its constant, the high-frequency
                diminution and the low-cut filter
    spectrum    sample: Fourier amplitudes at the response-spectrum frequencies
    timeseries  windows, padding, Fourier amplitudes of a series, velocity and the accelerogram of one subfault
    pulse       Mavroeidis and Papageorgiou pulse added to the summed accelerogram
    response    pseudo-acceleration response spectrum of the summed accelerogram
    average     accumulation of the Fourier spectrum and of single values, and their averages over simulations
    output      the text files that the main program writes
    simulate    run_exsim, the main program: loops over sites, hypocentres and simulations
    _f32        float32 elementwise math used by the modules above

Conventions: arrays are 0-based. Subfault numbers i, j and hypocentre numbers i0, j0 are 1-based, as in the
Fortran output files. REAL values are float32. The generator state is the smsim.rng.Rng of the Params (p.rng), and
no module has state. No array has a fixed size: the Fortran limits on sites, spreading segments, path-duration
hinges, frequencies, table points and samples do not exist here.
"""

from .params import Params, read_params, write_params, get_amps

__all__ = ["Params", "read_params", "write_params", "get_amps"]
