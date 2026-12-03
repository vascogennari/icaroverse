import numpy as np
import os, logging
import time

from importlib.resources import files

import bilby
from astropy.time import Time


# -------------------------------------------------------------------------- #
#                            bilby implementation                            #
# -------------------------------------------------------------------------- #

# Utils
def clean_dict(d, keys):
    """Remove dictionary entries"""
    for key in keys:
        if key in d: d.pop(key)

def bring_to_next_power_of_2(x):
    if x <= 0: 
        raise ValueError("x must be positive")
    else:
        return np.power(2, np.ceil(np.log2(x)))

def chieff_from_wf_params(event_pars_dict):
    """
    Compute the effective spin parameter from the masses and spins
    
    Parameters
    ----------
    event_pars_dict: dict of float or array-like
        Dictionary containing masses and spins with following keys:
        (mass_1, mass_2, a_1, a_2, tilt_1, tilt_2)
    """
    mass_1, mass_2 = event_pars_dict['mass_1'], event_pars_dict['mass_2']
    a_1, a_2       = event_pars_dict['a_1']   , event_pars_dict['a_2']
    tilt_1, tilt_2 = event_pars_dict['tilt_1'], event_pars_dict['tilt_2']
    chi_1, chi_2 = a_1 * np.cos(tilt_1), a_2 * np.cos(tilt_2)
    chi_eff = (mass_1 * chi_1 + mass_2 * chi_2) / (mass_1 + mass_2)
    return chi_eff

def tell_me_ifos_on(run='opt'):
    """
    Function to return the IFOs on. Based on IGWN reported and expected duty cycles.

    * For O3, values are based on S.Mastrogiovanni's scripts for MICEcat MDC.

    * For O4, total runtime spans May 24th 2023 to October 7th 2025.
      Two commisionning breaks are taken into account (that contribute to the [] output),
      V1 starts O4 after 1st break, K1 starts after second break.
      The present function only implements duty cycles of the periods outside the commisionning breaks.
      (ie. to be consistent in a simulation the total observation time should be set to the total O4 duration, 
      minus the duration of the two commisionning breaks. NB: this is implemented in run_to_time_window())
      (see https://observing.docs.ligo.org/plan/ and https://wiki.ligo.org/LSC/JRPComm/ObsRun4)

    * For O5, 70% duty cycle is assumed for each detector independently.

    Parameters
    ----------
    run: str
        observing run, available: O3, O4, O5, opt (NB: opt yields 100% full network)

    Returns
    -------
    ifos: list
        list of IFOs on, random subset of [H1, L1, V1, K1] based on run's duty cycle
    """
    if run == 'opt':
        ifos = ['H1', 'L1', 'V1', 'K1']
    elif run == 'O3':
        lucky = np.random.rand()
        if   lucky < 0.50: ifos = ['H1', 'L1', 'V1']
        elif lucky < 0.64: ifos = ['H1', 'L1', '  ']
        elif lucky < 0.78: ifos = ['H1', '  ', 'V1']
        elif lucky < 0.92: ifos = ['  ', 'L1', 'V1']
        elif lucky < 0.94: ifos = ['H1', '  ', '  ']
        elif lucky < 0.96: ifos = ['  ', 'L1', '  ']
        elif lucky < 0.98: ifos = ['  ', '  ', 'V1']
        else:              ifos = ['  ', '  ', '  ']
    elif run == 'O4':
        lucky = np.random.rand()
        if   lucky < 0.0371: ifos = ['L1', 'H1', 'V1', 'K1']
        elif lucky < 0.2438: ifos = ['L1', 'H1', 'V1', '  ']
        elif lucky < 0.2858: ifos = ['L1', 'H1', '  ', 'K1']
        elif lucky < 0.5200: ifos = ['L1', 'H1', '  ', '  ']
        elif lucky < 0.5400: ifos = ['L1', '  ', 'V1', 'K1']
        elif lucky < 0.6513: ifos = ['L1', '  ', 'V1', '  ']
        elif lucky < 0.6739: ifos = ['L1', '  ', '  ', 'K1']
        elif lucky < 0.8000: ifos = ['L1', '  ', '  ', '  ']
        elif lucky < 0.8093: ifos = ['  ', 'H1', 'V1', 'K1']
        elif lucky < 0.8610: ifos = ['  ', 'H1', 'V1', '  ']
        elif lucky < 0.8715: ifos = ['  ', 'H1', '  ', 'K1']
        elif lucky < 0.9300: ifos = ['  ', 'H1', '  ', '  ']
        elif lucky < 0.9350: ifos = ['  ', '  ', 'V1', 'K1']
        elif lucky < 0.9628: ifos = ['  ', '  ', 'V1', '  ']
        elif lucky < 0.9685: ifos = ['  ', '  ', '  ', 'K1']
        else:                ifos = ['  ', '  ', '  ', '  ']
    elif run == 'O5':
        lucky = np.random.rand()
        if   lucky < 0.2744: ifos = ['L1', 'H1', 'V1', 'K1']
        elif lucky < 0.3920: ifos = ['L1', 'H1', 'V1', '  ']
        elif lucky < 0.5096: ifos = ['L1', 'H1', '  ', 'K1']
        elif lucky < 0.5600: ifos = ['L1', 'H1', '  ', '  ']
        elif lucky < 0.6776: ifos = ['L1', '  ', 'V1', 'K1']
        elif lucky < 0.7280: ifos = ['L1', '  ', 'V1', '  ']
        elif lucky < 0.7784: ifos = ['L1', '  ', '  ', 'K1']
        elif lucky < 0.8000: ifos = ['L1', '  ', '  ', '  ']
        elif lucky < 0.8686: ifos = ['  ', 'H1', 'V1', 'K1']
        elif lucky < 0.8980: ifos = ['  ', 'H1', 'V1', '  ']
        elif lucky < 0.9274: ifos = ['  ', 'H1', '  ', 'K1']
        elif lucky < 0.9400: ifos = ['  ', 'H1', '  ', '  ']
        elif lucky < 0.9694: ifos = ['  ', '  ', 'V1', 'K1']
        elif lucky < 0.9820: ifos = ['  ', '  ', 'V1', '  ']
        elif lucky < 0.9946: ifos = ['  ', '  ', '  ', 'K1']
        else:                ifos = ['  ', '  ', '  ', '  ']
    else:
        raise AssertionError(f"{run} is not an available option for tell_me_ifos_on(). Please choose from 'O3', 'O4', 'O5', 'opt'.")
    return ifos

def run_to_time_window(observing_run='O3'):
    """
    Computes the gps time for the start and end of the observing run.

    For O4, the starting date is artificially forwarded in time 
    by the duration fo the two commmisionning breaks
    (see https://observing.docs.ligo.org/plan/ and https://wiki.ligo.org/LSC/JRPComm/ObsRun4)
    
    Parameters
    ----------
    observing_run: str
        Choose from O3, O4, O5
    
    Returns
    -------
    (start, end): 2-tuple of floats
        starting and ending gps time of the observing_run 
    """
    if observing_run == 'O3':
        return (Time('2019-04-01').to_value('gps'), Time('2020-03-27').to_value('gps'))
    elif observing_run == 'O4':
        return (Time('2023-10-20').to_value('gps'), Time('2025-10-07').to_value('gps'))
    elif observing_run == 'O5':
        return (Time('2028-01-01').to_value('gps'), Time('2030-12-31').to_value('gps'))
    else:
        raise AssertionError(f"{observing_run} is not an available option for run_to_time_window(). Please choose from 'O3', 'O4', 'O5'.")

def there_is_fully_parametrised_spins(event_dict):
    """
    Check if event_dict contains all six parameters for the binary spins
    in (a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl) parametrization.

    Parameters
    ----------
    event_dict: dict
        dictionary containing CBC parameters

    Returns
    -------
    res: bool
        True if all six spin parameters are given in the event_dict
    """
    return (
        ('a_1'    in event_dict) and 
        ('a_2'    in event_dict) and 
        ('tilt_1' in event_dict) and 
        ('tilt_2' in event_dict) and 
        ('phi_12' in event_dict) and 
        ('phi_jl' in event_dict) 
    )



# Class to compute SNR & draw missing single event parameters
class BilbyDetectionPipeline():

    def __init__(self, observing_run, reference_frequency=20., sampling_frequency=2048., approximant='IMRPhenomXPHM', precessing_apx=True, duration=None, start_time=None):
        """
        A class that initialises a simulated event with some single event parameters, 
        drawing the missing ones, and injecting the signal 
        generated from the desired approximant in some detector network.

        Parameters
        ----------
        observing_run: str
            LVK observing run. Used to load the correct PSD for bilby detector objects. Choose from O3, O4, O5.
        reference_frequency: float
            lower bound of the frequency range used to compute signals inner products in frequency domain
        sampling_frequency: float
            twice the higher bound of the frequency range used to compute signals inner products in frequency domain 
            (the latter often being the Nyquist frequency)
        approximant: str
            waveform approximant (default: IMRPhenomXPHM)
        """
        # Get location of PSD files from the package
        self.psd_dir = files('icaroverse.data.psd')
        self.observing_run = observing_run
        self.load_psd_from_file()
        self.reference_frequency = reference_frequency
        self.sampling_frequency = sampling_frequency
        self.approximant = approximant
        self.precessing_apx = precessing_apx
        self.duration = duration
        self.start_time = start_time

    def load_psd_from_file(self):
        self.all_ifos_available_psd_dict = {
            ifo: bilby.gw.detector.PowerSpectralDensity(
                asd_file = os.path.join(self.psd_dir, f"{ifo}_{self.observing_run}.txt")
            )
            for ifo in ['H1', 'L1', 'V1'] + ['K1']*(self.observing_run in {'O4', 'O5'})
        }

    def set_event_dict(self, init_dict, flag_set_duration_and_start_time=False):
        """
        Stocks all single event parameters in a dictionary eventually containing 
        - geocent_time
        - mass_1
        - mass_2
        - luminosity_distance
        - dec
        - ra
        - theta_jn
        - psi
        - phase
        - a_1
        - a_2
        - tilt_1
        - tilt_2
        - phi_12
        - phi_jl
        - ifos_on
        
        Parameter
        ---------
        init_dict: dict
            dictionary with single event parameters, 
            at least (mass_1, mass_2, luminosity_distance)
        """
        self.event_dict = init_dict
        if 'geocent_time' not in self.event_dict: 
            self.draw_geocent_time()
        if not there_is_fully_parametrised_spins(self.event_dict): 
            self.draw_spins()
        if ('ra' not in self.event_dict) or ('dec' not in self.event_dict):
            self.draw_skyloc()
        if 'theta_jn' not in self.event_dict: 
            self.draw_inclination()
        if 'psi' not in self.event_dict: 
            self.draw_polarization()
        if 'phase' not in self.event_dict: 
            self.draw_phase()
        if 'ifos_on' not in self.event_dict: 
            self.draw_ifos_on()

        if flag_set_duration_and_start_time:
            self.set_duration_and_start_time()

    def draw_geocent_time(self):
        """
        Draw GPS time uniformly in the time window associated to self.observing_run
        """
        t_gps_start, t_gps_end = run_to_time_window(self.observing_run)
        self.event_dict['geocent_time'] = np.random.uniform(t_gps_start, t_gps_end)

    def draw_spins(self):
        """
        Draw spins, with the (a_1, tilt_1, a_2, tilt_2, phi_12, phi_jl) parametrisation.
        Spin vectors distribution is uniform in magnitude and istropic in orientation (see https://zenodo.org/records/7890437)
        (see eg. http://corysimon.github.io/articles/uniformdistn-on-sphere/ for unit 2-sphere sampling)

        * Kerr parameters a are drawn such that a is uniform in [0, 1]
        * cos(tilt) is drawn uniformly from [-1, 1] 
          (So that spin orientation is sampled uniformly on the unit sphere), 
        * phi_12 and phi_jl are drawn uniformly from [0, 2*pi]
        """
        self.event_dict['a_1']    = np.random.uniform(0., 1.)
        self.event_dict['a_2']    = np.random.uniform(0., 1.)
        self.event_dict['tilt_1'] = np.arccos(np.random.uniform(-1., 1.))
        self.event_dict['tilt_2'] = np.arccos(np.random.uniform(-1., 1.))
        self.event_dict['phi_12'] = np.random.uniform(0., 2*np.pi)
        self.event_dict['phi_jl'] = np.random.uniform(0., 2*np.pi)

    def draw_skyloc(self):
        """
        Draw the sky localization uniformly on the unit sphere
        (see http://corysimon.github.io/articles/uniformdistn-on-sphere/)
        
        * rignt ascention is drawn uniformly from [0, 2*pi]
        * cos(pi/2 - declination) is drawn randomly in [-1, 1]
        """
        self.event_dict['ra']           = np.random.uniform(0., 2*np.pi)
        self.event_dict['dec']          = np.pi/2 - np.arccos(np.random.uniform(-1., 1.))

    def draw_inclination(self):
        """
        Draw the inclination so that binary orientation is uniform on unit sphere
        
        * cos(theta_jn) is drawn randomly in [-1, 1]
        """
        self.event_dict['theta_jn']     = np.arccos(np.random.uniform(-1., 1.))

    def draw_polarization(self):
        """
        Draw polarization angle uniformly in [0, 2*pi]
        """
        self.event_dict['psi']          = np.random.uniform(0., 2*np.pi)

    def draw_phase(self):
        """
        Draw reference phare uniformly in [0, 2*pi]
        """
        self.event_dict['phase']        = np.random.uniform(0., 2*np.pi)

    def draw_ifos_on(self):
        """
        Draw ifos_on based on detectors duty cycles.
        """
        self.event_dict['ifos_on']      = tell_me_ifos_on(run = self.observing_run)
    
    def set_duration_and_start_time(self):
        """Title says all"""
        time_to_merger = bilby.gw.utils.calculate_time_to_merger(
            self.reference_frequency,
            self.event_dict['mass_1'],
            self.event_dict['mass_2'],
            chi = chieff_from_wf_params(self.event_dict),
            safety = 1.1,
        )
        # The duration of signal considered is time_to_merger + 4s
        self.duration = bring_to_next_power_of_2(int(np.ceil(time_to_merger)) + 4)
        # The start time is set to be at self.duration +1s before the geocent_time of the event.
        self.start_time = self.event_dict['geocent_time'] - (self.duration - 1.)


    def check_all_parameters_present(self):
        """
        Checks that all the expected CBC parameters are present in self.event_dict
        """
        if not (
            ('geocent_time' in self.event_dict) and
            ('mass_1' in self.event_dict) and
            ('mass_2' in self.event_dict) and
            ('luminosity_distance' in self.event_dict) and
            ('dec' in self.event_dict) and
            ('ra' in self.event_dict) and
            ('theta_jn' in self.event_dict) and
            ('psi' in self.event_dict) and
            ('phase' in self.event_dict) and
            ('a_1' in self.event_dict) and
            ('a_2' in self.event_dict) and
            ('tilt_1' in self.event_dict) and
            ('tilt_2' in self.event_dict) and
            ('phi_12' in self.event_dict) and
            ('phi_jl' in self.event_dict) and
            ('ifos_on' in self.event_dict)
        ):
            raise KeyError("Some single event parameters are missing for SNR computation. Please consider reloading the event dict with the set_event_dict() method")

    def set_random_seed(self):
        """
        Sets numpy's RNG seed to the one tied to the event  in self.event_dict.
        If no seed is present in self.event_dict, draws one.
        """
        if 'seed' not in self.event_dict:
            self.event_dict['seed'] = int(time.time()) + np.random.randint(1000000)
        np.random.seed(self.event_dict['seed'])

    def set_ifos_list(self):
        """
        Initialize bilby's interferometers list 
        from the (already loaded) available PSDs
        stored in self.all_ifos_available_psd_dict.
        """
        ifos_on = [ifo for ifo in self.event_dict['ifos_on'] if ifo != '  ']
        self.ifos_list = bilby.gw.detector.InterferometerList(ifos_on)
        for i, ifo in enumerate(ifos_on):
            self.ifos_list[i].power_spectral_density = self.all_ifos_available_psd_dict[ifo]

    def set_frequency_mask(self):
        """
        Manually sets the frequency_mask attribute of bilby's Interferometers objects
        based on the frequency_array, the minimum and maximum frequencies of each Interferometer.
        """
        for ifo in self.ifos_list:
            ifo.frequency_mask = ((ifo.strain_data.minimum_frequency < self.ifos_list.frequency_array) & 
                                  (self.ifos_list.frequency_array < ifo.strain_data.maximum_frequency))

    def set_waveform_generator(self):
        # Setup the Bilby waveform
        waveform_arguments = dict(
            waveform_approximant = self.approximant,
            reference_frequency  = self.reference_frequency
        )
        self.waveform_generator = bilby.gw.waveform_generator.WaveformGenerator(
            sampling_frequency            = self.sampling_frequency, 
            duration                      = self.duration,
            frequency_domain_source_model = bilby.gw.source.lal_binary_black_hole,
            parameter_conversion          = bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters,
            waveform_arguments            = waveform_arguments
        )
    
    def set_strain_data_from_psd(self):
        """
        Set the strain data in all the detectors of the network from the loaded PSDs.
        """
        # Setup ifos strain data from psd
        self.set_random_seed()
        self.ifos_list.set_strain_data_from_power_spectral_densities(
            sampling_frequency = self.sampling_frequency, 
            duration           = self.duration,
            start_time         = self.start_time,
        )

    def set_strain_data_from_arrays(self, strain_data_list):
        """
        Set strain data in all of the detectors of the network from given arrays.

        Note that the strain_data_list should contain the same number of strain arrays as detectors in the network (i.e len(strain_data_list) == len(self.ifos_list))
        and to ensure consistent simulation:
        > strain_data_list[i] should be the strain to put in the interferometer self.ifos_list[i].
        > duration and start time should match the ones that would be computed from the event contained in self.event_dict().

        """
        # Setup ifos strain data from psd
        for ifo, strain_data in zip(self.ifos_list, strain_data_list):
            ifo.set_strain_data_from_frequency_domain_strain(
                strain_data, 
                sampling_frequency = self.sampling_frequency, 
                duration           = self.duration, 
                start_time         = self.start_time,
            )

    def inject_signal(self):
        """
        Inject GW signal into each detector of the network.
        """

        self.check_all_parameters_present()
        # update the frequency mask (it doesn't update by itself : brute force way of solving the issue)
        self.set_frequency_mask()

        # Inject signals
        if self.precessing_apx:
            # keep 3D spins fro precessing approximant.
            self.projected_event_dict = self.event_dict
            self.ifos_list.inject_signal(
                waveform_generator = self.waveform_generator,
                parameters = self.event_dict
            )
        else:
            # project spins along the z-axis in case of a non precessing waveform approximant
            self.projected_event_dict = self.event_dict.copy()
            self.projected_event_dict['chi_1'] = self.event_dict['a_1'] * np.cos(self.event_dict['tilt_1'])
            self.projected_event_dict['chi_2'] = self.event_dict['a_2'] * np.cos(self.event_dict['tilt_2'])
            clean_dict(self.projected_event_dict, ['a_1', 'a_2', 'tilt_1', 'tilt_2', 'phi_12', 'phi_jl'])
            self.ifos_list.inject_signal(
                waveform_generator = self.waveform_generator,
                parameters = self.projected_event_dict
            )

    def compute_matched_filter_SNR(self):
        """
        Compute the matched filter SNR for the event with parameters stored in self.event_dict.
        """
        # Compute network SNR (with interferometers on)
        matched_filter_SNR = np.sqrt(np.sum([
            np.real(self.ifos_list.meta_data[ifo]['matched_filter_SNR'])**2. 
            for ifo in self.event_dict['ifos_on']
            if ifo != '  '
        ]))
        self.event_dict['matched_filter_SNR'] = matched_filter_SNR

        return self.event_dict


# -------------------------------------------------------------------------- #
#                          lisabeta  implementation                          #
# -------------------------------------------------------------------------- #

try:
    import lisabeta.lisa.lisa as lisabeta

    class LisabetaDetectionPipeline():
        '''
        Class to compute MBHB SNR & draw missing single event parameters using lisabeta.
        '''
        def __init__(self, m1d, q, dL, Tobs = 4.):

            self.m1d = m1d
            self.q = q
            self.dL = dL
            self.Tobs = Tobs

        def draw_additional_parameters(self):

            N = len(self.m1d)

            # Randomize the remaining parameters
            self.t0 = np.random.uniform(0., self.Tobs, N)

            # Isotropic binary orientation
            self.inc = np.arccos(np.random.uniform(-1., 1., N))
            self.phi = np.random.uniform(-np.pi, np.pi, N)

            # Isotropic sky position
            self.lambd = np.random.uniform(-np.pi, np.pi, N)
            self.beta = np.arcsin(np.random.uniform(-1., 1., N))

            # Uniform polarization angle
            self.psi = np.random.uniform(0., np.pi, N)

            # Spin magnitudes: uniform in [0, 1]
            self.a_1 = np.random.uniform(0., 1., N)
            self.a_2 = np.random.uniform(0., 1., N)

            # Spin orientations: isotropic
            self.tilt_1 = np.arccos(np.random.uniform(-1., 1., N))
            self.tilt_2 = np.arccos(np.random.uniform(-1., 1., N))

            # Aligned spin components
            self.chi1 = self.a_1 * np.cos(self.tilt_1)
            self.chi2 = self.a_2 * np.cos(self.tilt_2)

            params = {
                't0': self.t0,
                'inc': self.inc,
                'phi': self.phi,
                'lambda': self.lambd,
                'beta': self.beta,
                'psi': self.psi,
                'chi1': self.chi1,
                'chi2': self.chi2
            }

            return params

        def compute_optimal_SNR(self):

            SNR = []

            i = 0
            for mi, qi, di in zip(self.m1d, self.q, self.dL):
                
                M = mi + mi / qi

                params = {
                    'M':      M,              # Total *redshifted* mass M=m1+m2 [M_odot]
                    'q':      qi,             # Mass ratio q=m1/m2
                    'dist':   di,             # Luminosity distance [Mpc]
                    'chi1':   self.chi1[i],   # Dimensionless spin 1 component along orbital momentum
                    'chi2':   self.chi2[i],   # Dimensionless spin 2 component along orbital momentum
                    'inc':    self.inc[i],    # Inclination, observer's colatitude in source-frame
                    'phi':    self.phi[i],    # Phase, observer's longitude in source-frame
                    'lambda': self.lambd[i],  # Longitude in the sky
                    'beta':   self.beta[i],   # Latitude in the sky
                    'psi':    self.psi[i],    # Polarization angle

                    'Deltat': 0.,             # Time shift of coalescence, s -- coalescence is at t0*yr + Deltat*s, t0 in waveform_params
                    'Lframe': True            # Flag indicating whether angles and Deltat pertain to the L-frame or SSB-frame
                }
                
                waveform_params = {
                    
                    # Frequency range
                    'minf':                  1e-10,
                    'maxf':                  0.5,
                    
                    't0':                    self.t0[i],  # Reference epoch of coalescence, yr -- coalescence is at t0*yr + Deltat*s, Deltat in params
                    'timetomerger_max':      self.Tobs,   # Always cut signals timetomerger_max*yr before merger -- to avoid needlessly long signals using minf
                    'DeltatL_cut':           None,        # Option to cut the signal pre-merger -- must be in L-frame
                    
                    # Further options to cut signals
                    'fend':                  None,
                    'tmin':                  None,
                    'tmax':                  None,

                    # Options for the time and phase alignment -- development/testing
                    'phiref':                0.0,
                    'fref_for_phiref':       0.0,
                    'tref':                  0.0,
                    'fref_for_tref':         0.0,
                    'toffset':               0.0,
                    'force_phiref_fref':     True,
                    
                    # TDI channels to generate
                    'TDI':                   'TDIAET',

                    # Internal accuracy params
                    'acc':                   1e-4,
                    'order_fresnel_stencil': 0,

                    # Waveform approximant and set of harmonics to use
                    'approximant':           'IMRPhenomXHM',
                    'modes':                 None,

                    # LISA response options
                    'LISAconst':             'Proposal',
                    'responseapprox':        'full',
                    'frozenLISA':            False,
                    'TDIrescaled':           True,
                    
                    # Noise options -- can also be given as a numpy array for interpolation
                    'LISAnoise': {
                        'InstrumentalNoise':       'SciRDv1',
                        'WDbackground':            True,
                        'WDduration' :             self.Tobs,
                        'lowf_add_pm_noise_f0':    0.0,
                        'lowf_add_pm_noise_alpha': 2.0
                    }
                }
                
                # Generate the waveform
                tdi_signal = lisabeta.GenerateLISATDISignal_SMBH(params, **waveform_params)
                SNR.append(tdi_signal['SNR'])
                i += 1

                self.snr = np.array(SNR)
            
            return self.snr

        def cut_SNR(self, snr_thr = 10):
            '''
            Apply a cut in snr : snr > snrthr
            Returns the indices of each event that fits the criterion.
            '''
            indices = np.where((self.snr >= snr_thr))[0]

            return indices

except (ModuleNotFoundError, ImportError):
    logging.warning("Failed to import lisabeta. (See https://pypi.org/project/lisabeta/)")


try:
    from poplar.nn.networks import load_model
    from scipy.stats import truncnorm
    import torch

    class PoplarDetectionPipeline():
        '''
        Class to compute EMRI SNR & draw missing single event parameters using poplar.
        '''
        def __init__(self, m1d, m2d, dL, model_path):

            self.m1d = np.asarray(m1d).reshape(-1)
            self.m2d = np.asarray(m2d).reshape(-1)
            self.dL = np.asarray(dL).reshape(-1)

            try:
                self.model = load_model(str(model_path))
                self.model.eval()
            except Exception as e:
                raise ValueError(
                    "Poplar model for EMRI SNR computation not found."
                ) from e

        def draw_additional_parameters(self):

            N = len(self.m1d)

            # Required for how the catalogues are constructed
            self.t_back = np.random.uniform(0., 10., N)

            # EMRI parameters. These ranges are based
            # on the EMRI population model considered.
            self.a = np.random.uniform(0.96, 0.999, N)
            self.e0 = np.random.uniform(0., 1., N)
            self.Y0 = np.random.uniform(-1., 1., N)

            # Truncated normal distribution for p0
            mean, sigma = 13., 13.
            a_trunc = (3.5 - mean) / sigma

            self.p0 = truncnorm.rvs(
                a_trunc, np.inf,
                loc=mean, scale=sigma, size=N
            )

            return {
                't_back': self.t_back,
                'a': self.a,
                'e0': self.e0,
                'Y0': self.Y0,
                'p0': self.p0
            }

        def wrap_model_inputs(self):

            x = np.column_stack((
                self.m1d, self.m2d, self.a, self.e0,
                self.p0, self.Y0, self.t_back
            ))

            # Logarithmic mass transformation used in training
            x[:, :2] = np.log10(x[:, :2])

            return torch.as_tensor(x, dtype=torch.float32)

        def compute_optimal_SNR(self):

            x = self.wrap_model_inputs()
            dl = torch.as_tensor(self.dL, dtype=torch.float32)
            n = len(x)

            if n == 1:
                x, dl = x.repeat(2, 1), dl.repeat(2)

            with torch.no_grad():
                out = self.model.run_on_dataset(
                    x,
                    n_batches=1,
                    luminosity_distances=dl
                )

            self.snr = (
                out.detach().cpu().numpy().ravel()[:n]
                if isinstance(out, torch.Tensor)
                else np.asarray(out).ravel()[:n]
            )

            return self.snr

        def cut_SNR(self, snr_thr = 20):
            '''
            Apply a cut in snr : snr > snrthr
            Returns the indices of each event that fits the criterion.
            '''
            indices = np.where((self.snr >= snr_thr))[0]

            return indices

except (ModuleNotFoundError, ImportError):
    logging.warning("Failed to import poplar. (See https://pypi.org/project/poplar/)")
