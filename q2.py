import numpy as np

# Constants
MU = 3.986004418e14  # m^3/s^2
RE = 6371e3   # m
J2 = 1.08263e-3 # Earth oblateness coefficient
DEG = np.pi / 180
omega_earth = 7.2921150e-5 # rad/s
omega_sun = 2 * np.pi / 365.25 / 86400 # rad/s, mean Sun angular velocity

# Orbital parameters
SMA = 6928e3
INC = 97.6 * DEG
ECC = 0.0   # circular
h = SMA - RE

# Step 1: Basic orbital parameters
T = 2 * np.pi * np.sqrt(SMA**3 / MU)
n = 2 * np.pi / T   # mean motion (rad/s)
orbits_per_day = 86400 / T

print(f"Orbital period: {T:.1f} s  ({T/60:.2f} min)")
print(f"Orbits per day: {orbits_per_day:.2f}")
print(f"Altitude:{h/1e3:.1f} km")

# Step 2: SSO consistency check
# SSO requires nodal precession rate = Sun's mean motion (~0.9856 deg/day)
# dΩ/dt = -3/2 * n * J2 * (RE/a)^2 * cos(i) / (1-e^2)^2
# Setting this equal to omega_sun and solving for i:
cos_i_sso = -omega_sun / (1.5 * n * J2 * (RE / SMA)**2 / (1 - ECC**2)**2)
inc_sso_required = np.degrees(np.arccos(cos_i_sso))

# J2 precession rate at the given inclination (for reference)
Omega_dot = -1.5 * n * J2 * (RE / SMA)**2 * np.cos(INC) / (1 - ECC**2)**2
Omega_dot_deg_day = np.degrees(Omega_dot) * 86400

print(f"\n SSO Consistency Check")
print(f"Given inclination: {np.degrees(INC):.2f} deg")
print(f"SSO-required inclination: {inc_sso_required:.2f} deg")
print(f"Difference: {abs(np.degrees(INC) - inc_sso_required):.2f} deg")
print(f"J2 precession @ given INC: {Omega_dot_deg_day:+.4f} deg/day")
print(f"Sun regression rate: +0.9856 deg/day (required for SSO)")
if abs(np.degrees(INC) - inc_sso_required) < 0.2:
    print(f"  ✓ Orbit is consistent with SSO to within 0.2 deg")
else:
    print(f"  ⚠ Orbit deviates from ideal SSO — LTAN will drift over mission lifetime")

# Step 3: LTAN → RAAN at epoch
# Launch epoch: Q4 2026 — use 1 November 2026 as representative date
# LTAN = 13:30 (given), i.e. 13.5 hours
# RAAN = LTAN_angle - GMST(epoch) + (LTAN - 12h) * 15 deg/hr ... more precisely:
# The Sun's right ascension at the epoch sets the relationship.
# RAAN = RA_sun(epoch) + (LTAN - 12:00) * 15 deg/hr
# RA_sun for 1 Nov 2026 ≈ 210 deg (Sun is in Libra/Scorpio region)
# Computed via mean longitude of Sun:
# L_sun ≈ 280.46 + 0.9856474 * d  where d = days since J2000 (1 Jan 2000 12:00 TT)
d_epoch = (2026 - 2000) * 365.25 + 304   # approx days to 1 Nov 2026 from J2000
L_sun  = (280.46 + 0.9856474 * d_epoch) % 360   # mean longitude (deg)
# Mean anomaly
M_sun  = (357.528 + 0.9856003 * d_epoch) % 360
# Equation of centre (first-order)
lambda_sun = L_sun + 1.915 * np.sin(M_sun * DEG) + 0.020 * np.sin(2 * M_sun * DEG)
RA_sun = lambda_sun % 360  # approximate RA of Sun in degrees

LTAN_hours = 13.5   # 13:30
RAAN_0 = (RA_sun + (LTAN_hours - 12.0) * 15.0) % 360   # degrees
RAAN_0_rad = RAAN_0 * DEG

print(f"\n LTAN → RAAN at Epoch (1 Nov 2026)")
print(f"LTAN: {LTAN_hours:.1f} h (13:30)")
print(f"Sun RA at epoch: {RA_sun:.1f} deg")
print(f"RAAN at epoch: {RAAN_0:.1f} deg")

# Step 4: Simulate over 7 days
# NOTE: J2 nodal precession (~0.9856 deg/day for SSO) is not propagated explicitly.
# Over a 7-day window this introduces ~7 deg of RAAN error, which has a small but
# non-zero effect on pass statistics. For SSO specifically, this is the dominant
# orbital perturbation; it is acknowledged here and acceptable for a 7-day sim.
#
# NOTE: Ground track phasing (optimism/pessimism) — pass statistics are averaged
# over 7 days (~105 orbits) which substantially reduces sensitivity to initial phasing.

dt  = 10.0
t_total = 7 * 86400
t  = np.arange(0, t_total, dt)

# Argument of latitude
u = n * t

# Satellite position in orbital plane
x_orb = SMA * np.cos(u)
y_orb = SMA * np.sin(u)

# Rotate by inclination around x-axis (RAAN=0 frame)
x_eci_raan0 = x_orb
y_eci_raan0 = y_orb * np.cos(INC)
z_eci = y_orb * np.sin(INC)

# Apply RAAN rotation around z-axis
x_eci = x_eci_raan0 * np.cos(RAAN_0_rad) - y_eci_raan0 * np.sin(RAAN_0_rad)
y_eci = x_eci_raan0 * np.sin(RAAN_0_rad) + y_eci_raan0 * np.cos(RAAN_0_rad)

# Satellite latitude and ECI longitude
sat_lat = np.arcsin(z_eci / SMA)
sat_lon_eci = np.arctan2(y_eci, x_eci)

# Convert to ECEF: subtract Earth rotation from a fixed GMST at epoch
# (GMST offset doesn't affect relative pass statistics over 7 days)
sat_lon_ecef = sat_lon_eci - omega_earth * t

# Step 5: Elevation function
def elevation_angle(sat_lat, sat_lon, gs_lat, gs_lon):
    cos_gamma = (np.sin(gs_lat) * np.sin(sat_lat) +
                 np.cos(gs_lat) * np.cos(sat_lat) * np.cos(sat_lon - gs_lon))
    cos_gamma = np.clip(cos_gamma, -1, 1)
    gamma = np.arccos(cos_gamma)
    elev = np.arctan2(np.cos(gamma) - RE / SMA, np.sin(gamma))
    return elev

# Step 6: Ground stations
sofia_lat = 42.7 * DEG;  sofia_lon    = 23.3 * DEG
svalbard_lat = 78.0 * DEG;  svalbard_lon = 15.0 * DEG
elev_min = 7.0  * DEG

print(f"\nSimulating {t_total/86400:.0f} days at {dt}s timestep...")

elev_sofia = elevation_angle(sat_lat, sat_lon_ecef, sofia_lat, sofia_lon)
elev_svalbard = elevation_angle(sat_lat, sat_lon_ecef, svalbard_lat, svalbard_lon)

print(f"Max elevation Sofia: {np.degrees(np.max(elev_sofia)):.1f} deg")
print(f"Max elevation Svalbard: {np.degrees(np.max(elev_svalbard)):.1f} deg")

# Step 7: Pass analysis
def analyse_passes(elev, elev_min, dt):
    above = elev >= elev_min
    transitions = np.diff(above.astype(int))
    starts = np.where(transitions ==  1)[0]
    ends = np.where(transitions == -1)[0]
    if above[0]:  starts = np.concatenate([[0], starts])
    if above[-1]: ends = np.concatenate([ends, [len(above)-1]])
    n_passes = min(len(starts), len(ends))
    durations = (ends[:n_passes] - starts[:n_passes]) * dt
    return n_passes, durations

n_sofia, dur_sofia    = analyse_passes(elev_sofia, elev_min, dt)
n_svalbard, dur_svalbard = analyse_passes(elev_svalbard, elev_min, dt)

sim_days = t_total / 86400

print(f"\nSofia (42.7°N, 23.3°E)")
print(f"Total passes ({sim_days:.0f} days): {n_sofia}")
print(f"Passes per day: {n_sofia/sim_days:.1f}")
print(f"Avg pass duration: {np.mean(dur_sofia):.1f} s ({np.mean(dur_sofia)/60:.2f} min)")
print(f"Max pass duration: {np.max(dur_sofia):.1f} s ({np.max(dur_sofia)/60:.2f} min)")
print(f"Total contact time/day: {np.sum(dur_sofia)/sim_days/60:.1f} min")

print(f"\nSvalbard (78.0°N, 15.0°E) ")
print(f"Total passes ({sim_days:.0f} days): {n_svalbard}")
print(f"Passes per day: {n_svalbard/sim_days:.1f}")
print(f"Avg pass duration: {np.mean(dur_svalbard):.1f} s ({np.mean(dur_svalbard)/60:.2f} min)")
print(f"Max pass duration: {np.max(dur_svalbard):.1f} s ({np.max(dur_svalbard)/60:.2f} min)")
print(f"Total contact time/day: {np.sum(dur_svalbard)/sim_days/60:.1f} min")

print(f"\nCombined")
print(f"Total passes per day: {(n_sofia+n_svalbard)/sim_days:.1f}")
print(f"Total contact time/day: {(np.sum(dur_sofia)+np.sum(dur_svalbard))/sim_days/60:.1f} min")