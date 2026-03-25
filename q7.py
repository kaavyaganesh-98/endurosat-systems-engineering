import numpy as np

# Constants 
RE = 6371e3 # m
SMA = 6928e3 # m
MU = 3.986004418e14

# Orbital period (from Q2)
T = 2 * np.pi * np.sqrt(SMA**3 / MU)
T_min = T / 60
print(f"Orbital period: {T:.1f} s  ({T_min:.2f} min)")

orbits_per_day = 86400 / T
print(f"Orbits per day: {orbits_per_day:.2f}")

# Eclipse and sunlight fractions  
# Standard geometric approximation for circular orbit
# Eclipse half-angle
rho = np.arcsin(RE / SMA)
eclipse_fraction = rho / np.pi  # fraction of orbit in eclipse
sunlight_fraction = 1 - eclipse_fraction

t_sun = sunlight_fraction * T # seconds in sunlight per orbit
t_eclipse = eclipse_fraction * T # seconds in eclipse per orbit

print(f"\nSunlight fraction: {sunlight_fraction*100:.1f}%  ({t_sun/60:.2f} min)")
print(f"Eclipse fraction: {eclipse_fraction*100:.1f}%  ({t_eclipse/60:.2f} min)")

# Power values from spec  
# Bus power
P_bus_idle = 6.0 # W  (X-band SDR OFF)
P_bus_downlink = 45.0  # W  (X-band SDR transmitting)
P_bus_imaging  = 6.0 # W  (same as idle, SDR off during imaging)

# Payload power
P_payload_idle = 1.5 # W
P_payload_imaging = 10.0 # W
P_payload_downlink= 1.5 # W

# Total power per mode
P_idle = P_bus_idle + P_payload_idle # 7.5 W
P_imaging  = P_bus_imaging  + P_payload_imaging   # 16.0 W
P_downlink = P_bus_downlink + P_payload_downlink  # 46.5 W

print(f"\nPower modes:")
print(f"IDLE (sun-pointing): {P_idle:.1f} W")
print(f"Imaging: {P_imaging:.1f} W")
print(f"X-band downlink: {P_downlink:.1f} W")

# Solar generation
P_solar_peak = 54.0 # W peak during sun-pointing

# Mode durations per orbit  
# From Q2:
# - Svalbard: 12.1 passes/day, avg 7.70 min
# - Sofia: 4.0 passes/day, avg 7.73 min
# - Total: 16.1 passes/day

passes_svalbard_per_day = 12.1
passes_sofia_per_day = 4.0
avg_pass_duration = 7.7 * 60 # seconds

# Downlink passes per orbit
passes_svalbard_per_orbit = passes_svalbard_per_day / orbits_per_day
passes_sofia_per_orbit = passes_sofia_per_day    / orbits_per_day
total_passes_per_orbit = passes_svalbard_per_orbit + passes_sofia_per_orbit

# Downlink time per orbit
# Note: downlink only over Svalbard per Q6
t_downlink_per_orbit = passes_svalbard_per_orbit * avg_pass_duration
print(f"\nDownlink time per orbit: {t_downlink_per_orbit/60:.2f} min")

# Imaging time per orbit
# From Q3: max 45.9 min/day = 2754 s/day
# Per orbit:
t_imaging_per_day = 45.9 * 60   # seconds
t_imaging_per_orbit = t_imaging_per_day / orbits_per_day
print(f"Imaging time per orbit: {t_imaging_per_orbit/60:.2f} min")

# IDLE time = rest of orbit
t_idle_per_orbit = T - t_downlink_per_orbit - t_imaging_per_orbit
print(f"IDLE time per orbit: {t_idle_per_orbit/60:.2f} min")

# Sanity check
print(f"Total check: {(t_idle_per_orbit+t_imaging_per_orbit+t_downlink_per_orbit)/60:.2f} min (should be {T_min:.2f})")

# Energy consumed per orbit
E_idle = P_idle * t_idle_per_orbit # Joules
E_imaging = P_imaging * t_imaging_per_orbit # Joules
E_downlink = P_downlink * t_downlink_per_orbit # Joules
E_total = E_idle + E_imaging + E_downlink

print(f"\nEnergy consumed per orbit:")
print(f"IDLE: {E_idle/3600:.4f} Wh  ({t_idle_per_orbit/60:.1f} min @ {P_idle}W)")
print(f"Imaging: {E_imaging/3600:.4f} Wh  ({t_imaging_per_orbit/60:.1f} min @ {P_imaging}W)")
print(f"Downlink: {E_downlink/3600:.4f} Wh  ({t_downlink_per_orbit/60:.1f} min @ {P_downlink}W)")
print(f"TOTAL: {E_total/3600:.4f} Wh")

# Energy generated per orbit
# Solar panels generate P_solar_peak during sunlight
# During imaging: satellite is nadir-pointing, not sun-pointing
# Solar generation is reduced — use a derating factor
# During sun-pointing (IDLE): full 54W
# During nadir-pointing (imaging): reduced, assume ~70% of peak
# During downlink: assume satellite can maintain partial sun-pointing
# or use 54W if sun-pointing between passes

solar_eff_sunpointing = 1.0 # 100% during sun-pointing
solar_eff_nadir = 0.7 # ~70% during nadir (imaging)
solar_eff_downlink = 0.5 # ~50% during downlink (antenna pointing)

# Sunlight time breakdown
# Assume imaging and downlink happen during sunlight portions
# Eclipse = pure IDLE
t_sun_idle = t_sun - min(t_imaging_per_orbit, t_sun) - min(t_downlink_per_orbit, t_sun)
t_sun_idle = max(t_sun_idle, 0)
t_sun_imaging = min(t_imaging_per_orbit, t_sun)
t_sun_downlink = min(t_downlink_per_orbit, t_sun)

E_gen_idle = P_solar_peak * solar_eff_sunpointing * t_sun_idle
E_gen_imaging = P_solar_peak * solar_eff_nadir * t_sun_imaging
E_gen_downlink = P_solar_peak * solar_eff_downlink * t_sun_downlink
E_gen_total = E_gen_idle + E_gen_imaging + E_gen_downlink

print(f"\nEnergy generated per orbit:")
print(f"Sun-pointing (IDLE): {E_gen_idle/3600:.4f} Wh  ({t_sun_idle/60:.1f} min @ {P_solar_peak*solar_eff_sunpointing:.1f}W)")
print(f"Nadir (imaging): {E_gen_imaging/3600:.4f} Wh  ({t_sun_imaging/60:.1f} min @ {P_solar_peak*solar_eff_nadir:.1f}W)")
print(f"Downlink: {E_gen_downlink/3600:.4f} Wh  ({t_sun_downlink/60:.1f} min @ {P_solar_peak*solar_eff_downlink:.1f}W)")
print(f"TOTAL: {E_gen_total/3600:.4f} Wh")

# Energy balance
E_balance = E_gen_total - E_total
print(f"\nEnergy balance per orbit:")
print(f"Generated: {E_gen_total/3600:.4f} Wh")
print(f"Consumed: {E_total/3600:.4f} Wh")
print(f"Net: {E_balance/3600:.4f} Wh  ({'POSITIVE - charging' if E_balance > 0 else 'NEGATIVE - discharging'})")

# Summary table
print(f"\n{'='*55}")
print(f"SUMMARY")
print(f"{'='*55}")
print(f"Orbital period: {T_min:.2f} min")
print(f"Sunlight per orbit: {t_sun/60:.2f} min")
print(f"Eclipse per orbit: {t_eclipse/60:.2f} min")
print(f"Imaging time per orbit: {t_imaging_per_orbit/60:.2f} min")
print(f"Downlink time per orbit: {t_downlink_per_orbit/60:.2f} min")
print(f"IDLE time per orbit: {t_idle_per_orbit/60:.2f} min")
print(f"Energy consumed per orbit: {E_total/3600:.3f} Wh")
print(f"Energy generated per orbit: {E_gen_total/3600:.3f} Wh")
print(f"Net energy per orbit: {E_balance/3600:.3f} Wh")
print(f"Mean power consumed: {E_total/T:.2f} W")
print(f"Mean power generated: {E_gen_total/T:.2f} W")