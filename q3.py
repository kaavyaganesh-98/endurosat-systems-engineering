import numpy as np
from numpy import sqrt, log10, pi, log2

from math import erfc
erfc_vec = np.vectorize(erfc)

# Constants
c = 3e8 # speed of light m/s
k_B = 1.380649e-23  # Boltzmann constant J/K
RE = 6371e3 # Earth radius m
h_orbit = 557e3  # orbital altitude m
SMA = RE + h_orbit

DEG = np.pi / 180

# From Q2
elev_avg = 20.0 * DEG # typical average elevation during pass (deg)
elev_min = 7.0  * DEG # minimum elevation (worst case)

contact_svalbard = 93.5 * 60 # seconds per day
contact_sofia = 30.9 * 60 # seconds per day

# Slant range
def slant_range(elev, RE, SMA):
    """Slant range from ground station to satellite at given elevation angle."""
    d = np.sqrt((SMA)**2 - (RE * np.cos(elev))**2) - RE * np.sin(elev)
    return d

d_avg = slant_range(elev_avg, RE, SMA)
d_min = slant_range(elev_min, RE, SMA)
d_max = slant_range(0 * DEG,  RE, SMA)  # horizon

print(" Slant ranges ")
print(f" At 7 deg elevation (worst case): {d_min/1e3:.1f} km")
print(f" At 20 deg elevation (avg):       {d_avg/1e3:.1f} km")
print(f" At 90 deg elevation (overhead):  {slant_range(90*DEG, RE, SMA)/1e3:.1f} km")

# Free space path loss 
def fspl_db(d, freq):
    """Free space path loss in dB."""
    wavelength = c / freq
    return 20 * np.log10(4 * np.pi * d / wavelength)

# Link budget function 
def link_budget(tx_power_w, tx_gain_dbi, rx_gain_dbi,
                noise_temp_k, freq_hz, datarate_bps, d_m, label):
    """
    Compute Eb/N0 and BER for a link.
    Returns Eb/N0 in dB.
    """
    # EIRP
    tx_power_dbw = 10 * np.log10(tx_power_w)
    eirp_db = tx_power_dbw + tx_gain_dbi

    # Path loss
    fspl = fspl_db(d_m, freq_hz)

    # Received power
    rx_power_dbw = eirp_db - fspl + rx_gain_dbi

    # Noise
    noise_psd_dbw = 10 * np.log10(k_B * noise_temp_k)  # dBW/Hz

    # Eb/N0
    datarate_db = 10 * np.log10(datarate_bps)
    eb_n0_db = rx_power_dbw - noise_psd_dbw - datarate_db

    print(f"\n{label}")
    print(f"EIRP: {eirp_db:.2f} dBW")
    print(f"FSPL: {fspl:.2f} dB")
    print(f"Rx power: {rx_power_dbw:.2f} dBW")
    print(f"Noise PSD: {noise_psd_dbw:.2f} dBW/Hz")
    print(f"Data rate: {datarate_db:.2f} dBHz")
    print(f"Eb/N0: {eb_n0_db:.2f} dB")

    return eb_n0_db

# BER functions 
def ber_gfsk(eb_n0_db, modulation_index=0.5):
    """
    BER for GFSK modulation.
    Approximation: BER ~ 0.5 * erfc_vec(sqrt(modulation_index * Eb/N0))
    For h=0.5 (standard GFSK), this is a standard approximation.
    """
    eb_n0_linear = 10 ** (eb_n0_db / 10)
    ber = 0.5 * erfc_vec(np.sqrt(modulation_index * eb_n0_linear))
    return ber

def ber_32apsk_fec(eb_n0_db, fec_rate=2/3):
    """
    BER for 32-APSK with 2/3 FEC (DVB-S2X).
    32-APSK requires higher Eb/N0 than QPSK.
    Theoretical BER for 32-APSK (no FEC):
    Approximated using union bound for M-APSK.
    With 2/3 FEC, the coding gain is applied.
    
    For 32-APSK the minimum Eb/N0 for operation (quasi error free) 
    per DVB-S2X spec is approximately 12-14 dB.
    We use a standard approximation for the uncoded BER and then
    apply FEC threshold.
    """
    eb_n0_linear = 10 ** (eb_n0_db / 10)
    
    # 32-APSK approximate BER (union bound)
    # Minimum distance approximation for 32-APSK
    # d_min^2 / (2*N0) where d_min is normalized minimum distance
    # For 32-APSK with typical ring ratios, d_min^2 ~ 0.43 * Es/N0
    # Es/N0 = Eb/N0 * log2(M) * fec_rate = Eb/N0 * 5 * 2/3
    M = 32
    bits_per_symbol = np.log2(M)
    es_n0 = eb_n0_linear * bits_per_symbol * fec_rate
    
    # Approximate BER for 32-APSK
    # Using Q-function approximation with effective SNR
    d_min_sq = 0.43 * es_n0
    ber_uncoded = 0.5 * erfc_vec(np.sqrt(d_min_sq / 2))
    
    # With 2/3 LDPC FEC (DVB-S2X), the coded BER drops dramatically
    # above threshold. Model as:
    # - Below threshold (Eb/N0 < ~12 dB): BER ~ uncoded
    # - Above threshold: BER ~ 1e-7 (quasi error free per DVB-S2X)
    threshold_db = 12.0  # dB, approximate threshold for 32-APSK 2/3
    
    if eb_n0_db >= threshold_db:
        ber_coded = 1e-7  # quasi error free
    else:
        ber_coded = ber_uncoded  # FEC not effective below threshold
    
    return ber_coded, ber_uncoded

# PER function 
def per_from_ber(ber, packet_bytes=256):
    """Packet Error Rate for a given BER and packet size."""
    packet_bits = packet_bytes * 8
    per = 1 - (1 - ber) ** packet_bits
    return per

# Packet size
PACKET_BYTES = 256
PACKET_BITS  = PACKET_BYTES * 8

print("\n" + "="*55)
print("LINK BUDGET AND BER ANALYSIS")
print("="*55)

# LINK 1: S-band TMTC Downlink (space -> ground)

print("\n\n>>> S-BAND TMTC DOWNLINK (space to ground)")
print(f"Slant range at avg elevation: {d_avg/1e3:.1f} km")

eb_n0_sband_dl_avg = link_budget(
    tx_power_w = 0.5,
    tx_gain_dbi = 1.0,  # tumbling average
    rx_gain_dbi = 41.5,
    noise_temp_k = 500,
    freq_hz = 2210e6,
    datarate_bps = 125e3,
    d_m = d_avg,
    label  = "S-band TMTC Downlink (avg elevation)"
)

eb_n0_sband_dl_min = link_budget(
    tx_power_w = 0.5,
    tx_gain_dbi = 1.0,
    rx_gain_dbi = 41.5,
    noise_temp_k = 500,
    freq_hz = 2210e6,
    datarate_bps = 125e3,
    d_m = d_min,
    label = "S-band TMTC Downlink (7 deg elevation, worst case)"
)

ber_sband_dl_avg = ber_gfsk(eb_n0_sband_dl_avg)
ber_sband_dl_min = ber_gfsk(eb_n0_sband_dl_min)
per_sband_dl_avg = per_from_ber(ber_sband_dl_avg)
per_sband_dl_min = per_from_ber(ber_sband_dl_min)

print(f"\n  BER (avg elevation): {ber_sband_dl_avg:.2e}")
print(f"BER (7 deg, worst): {ber_sband_dl_min:.2e}")
print(f"PER (avg elevation): {per_sband_dl_avg:.2e}")
print(f"PER (7 deg, worst): {per_sband_dl_min:.2e}")


# LINK 2: S-band TMTC Uplink (ground -> space)

print("\n\n>>> S-BAND TMTC UPLINK (ground to space)")

eb_n0_sband_ul_avg = link_budget(
    tx_power_w = 20.0,
    tx_gain_dbi = 41.5,
    rx_gain_dbi = 1.0,       # tumbling average on satellite
    noise_temp_k = 400,       # satellite receiver noise temp
    freq_hz = 2045e6,
    datarate_bps = 125e3,
    d_m = d_avg,
    label = "S-band TMTC Uplink (avg elevation)"
)

eb_n0_sband_ul_min = link_budget(
    tx_power_w = 20.0,
    tx_gain_dbi = 41.5,
    rx_gain_dbi = 1.0,
    noise_temp_k = 400,
    freq_hz = 2045e6,
    datarate_bps = 125e3,
    d_m = d_min,
    label = "S-band TMTC Uplink (7 deg elevation, worst case)"
)

ber_sband_ul_avg = ber_gfsk(eb_n0_sband_ul_avg)
ber_sband_ul_min = ber_gfsk(eb_n0_sband_ul_min)
per_sband_ul_avg = per_from_ber(ber_sband_ul_avg)
per_sband_ul_min = per_from_ber(ber_sband_ul_min)

print(f"\n  BER (avg elevation): {ber_sband_ul_avg:.2e}")
print(f"BER (7 deg, worst): {ber_sband_ul_min:.2e}")
print(f"PER (avg elevation): {per_sband_ul_avg:.2e}")
print(f"PER (7 deg, worst): {per_sband_ul_min:.2e}")


# LINK 3: X-band Payload Downlink (space -> ground)

print("\n\n>>> X-BAND PAYLOAD DOWNLINK (space to ground)")

# Gross datarate 350 Mbps, with 2/3 FEC and 32-APSK
# Net (useful) datarate = gross * FEC rate
gross_datarate = 350e6   # bps
fec_rate = 2/3
net_datarate = gross_datarate * fec_rate
print(f"Gross datarate: {gross_datarate/1e6:.0f} Mbps")
print(f"Net datarate (after 2/3 FEC): {net_datarate/1e6:.1f} Mbps")

eb_n0_xband_avg = link_budget(
    tx_power_w = 2.0,
    tx_gain_dbi = 16.0,
    rx_gain_dbi = 53.0,
    noise_temp_k = 400,
    freq_hz = 8300e6,
    datarate_bps = gross_datarate,
    d_m = d_avg,
    label = "X-band Payload Downlink (avg elevation)"
)

eb_n0_xband_min = link_budget(
    tx_power_w = 2.0,
    tx_gain_dbi  = 16.0,
    rx_gain_dbi  = 53.0,
    noise_temp_k = 400,
    freq_hz = 8300e6,
    datarate_bps = gross_datarate,
    d_m = d_min,
    label = "X-band Payload Downlink (7 deg elevation, worst case)"
)

ber_xband_avg, ber_xband_avg_uncoded = ber_32apsk_fec(eb_n0_xband_avg)
ber_xband_min, ber_xband_min_uncoded = ber_32apsk_fec(eb_n0_xband_min)
per_xband_avg = per_from_ber(ber_xband_avg)
per_xband_min = per_from_ber(ber_xband_min)

print(f"\n  BER (avg elevation): {ber_xband_avg:.2e}")
print(f"BER (7 deg, worst): {ber_xband_min:.2e}")
print(f"PER (avg elevation): {per_xband_avg:.2e}")
print(f"PER (7 deg, worst): {per_xband_min:.2e}")

# DATA BUDGET

print("\n\n" + "="*55)
print("DATA BUDGET")
print("="*55)

# Total X-band contact time per day from Q2
contact_total = contact_svalbard + contact_sofia
print(f"\nContact time per day:")
print(f"Svalbard:{contact_svalbard/60:.1f} min")
print(f"Sofia: {contact_sofia/60:.1f} min")
print(f"Total: {contact_total/60:.1f} min")

# Mean data downlinked per day
# Use average elevation BER/PER for mean case
# Data downlinked = net_datarate * contact_time * (1 - PER)
data_per_day_bits = net_datarate * contact_total * (1 - per_xband_avg)
data_per_day_gb   = data_per_day_bits / 8 / 1e9

print(f"\nMean data downlinked per day:")
print(f"Net datarate: {net_datarate/1e6:.1f} Mbps")
print(f"Total contact time: {contact_total/60:.1f} min")
print(f"PER (avg): {per_xband_avg:.2e}")
print(f"Data per day: {data_per_day_bits/1e9:.2f} Gbits")
print(f"Data per day: {data_per_day_gb:.2f} GB")

# PAYLOAD OPERATION TIME

print("\n\n" + "="*55)
print("PAYLOAD OPERATION TIME")
print("="*55)

# Camera raw data rate from Q1 calculation
camera_raw_bps = 4096 * 8 * 12 * (1/622e-6)
print(f"\nCamera raw data rate: {camera_raw_bps/1e6:.1f} Mbps")

# Max imaging time = data budget / camera raw rate
max_imaging_time_s = data_per_day_bits / camera_raw_bps
max_imaging_time_min = max_imaging_time_s / 60

print(f"Data budget per day: {data_per_day_bits/1e9:.2f} Gbits")
print(f"Max imaging time/day: {max_imaging_time_s:.1f} s  ({max_imaging_time_min:.1f} min)")
print(f"Imaging duty cycle: {max_imaging_time_s/86400*100:.1f}%")

# Also show what one full pass of imaging produces
one_pass_imaging_s = 7.7 * 60  # average pass duration from Q2
one_pass_data_bits = camera_raw_bps * one_pass_imaging_s
one_pass_data_gb = one_pass_data_bits / 8 / 1e9
print(f"\nData produced per imaging pass (7.7 min):")
print(f"{one_pass_data_bits/1e9:.2f} Gbits  ({one_pass_data_gb:.2f} GB)")
print(f"Passes of imaging supportable per day: {data_per_day_bits/one_pass_data_bits:.1f}")