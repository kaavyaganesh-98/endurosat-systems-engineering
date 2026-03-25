# EnduroSat Systems Engineering Assessment

Solutions to the SEP (Systems Engineering Position) technical assessment for an 8U CubeSat Earth Observation mission.

## Questions answered

| Question | Topic | File |
|---|---|---|
| Q1 | Payload computer recommendation (COTS) | docs/Systems Engg Answers.pdf |
| Q2 | Ground station pass analysis | q2.py |
| Q3 | Link budget, BER, PER, data budget | q3.py |
| Q4 | SWOT analysis of payload computer candidates | docs/Systems Engg Answers.pdf |
| Q5 | UML use cases and sequence diagrams | docs/Systems Engg Answers.pdf |
| Q6 | Daily operations sequence (~15 orbits) | docs/Systems Engg Answers.pdf |
| Q7 | Power budget | q7.py |

## Running the code

```bash
python3 -m venv env
source env/bin/activate
pip install numpy
python3 q2.py
python3 q3.py
python3 q7.py
```

## Mission parameters

| Parameter | Value |
|---|---|
| Semi-major axis | 6928 km |
| Altitude | ~557 km |
| Inclination | 97.6 deg (SSO) |
| LTAN | 13:30 |
| Eccentricity | < 0.01 (circular) |
| Orbital period | 95.65 min |
| Orbits per day | 15.06 |

## Ground stations

| Station | Latitude | Longitude | Passes/day | Avg pass duration | Contact time/day |
|---|---|---|---|---|---|
| Sofia, Bulgaria | 42.7 N | 23.3 E | 4.0 | 7.73 min | 30.9 min |
| Svalbard, Norway | 78.0 N | 15.0 E | 12.1 | 7.70 min | 93.5 min |
| Combined | | | 16.1 | | 124.4 min |

## Key results

**Q2 Pass analysis (7 day simulation, 10s timestep)**
- Svalbard dominates contact time at 93.5 min/day due to near-polar SSO ground track
- Combined daily contact time: 124.4 min

**Q3 Link budget**
- S-band TMTC: Eb/N0 > 24 dB at worst case, effectively zero BER/PER
- X-band payload: Eb/N0 = 16.0 dB at avg elevation, 12.07 dB at 7 deg (threshold)
- Net downlink rate: 233.3 Mbps (350 Mbps gross, 2/3 FEC)
- Data downlinked per day: 217 GB
- Max imaging time: 45.9 min/day (data budget limited, not geometry limited)

**Q7 Power budget**
- Mean power consumed: 10.29 W
- Mean power generated: 31.68 W
- Net energy per orbit: +34.09 Wh (strongly positive)
- Eclipse fraction: 37.1% (35.53 min per orbit)

## Notes

- UML diagrams in Q5 are written in PlantUML notation and can be rendered at plantuml.com
- All numerical results are derived from first principles using only numpy
- Q6 concludes that imaging duty cycle is data-budget limited (45.9 min/day available) rather than geometry limited (~75-120 min/day visible over Europe)