# Gyroid Helmet: interactive project page

Companion page for the Gyroid karting helmet (Additive Design coursework).
Open `index.html` in a browser; everything runs locally, with no build step or server.

- **Impact:** LS-DYNA replay of an 8.3 m/s rear-upper roll-bar strike with a 6.1 kg headform.
  Baseline is the coursework candidate helmet (peak 200.1 g); ours is the final design (peak 180.2 g).
  The project screen limit is 275 g.
- **Airflow:** Fluent CFD of the symmetric helmet with three Gyroid inserts (35 Pa, 25 °C air, 0.9 mm mesh).
  Driving speed and track air temperature are adjustable and scaled from that case.
  The baseline is the same helmet with its channels, inserts and front inlet filled with EPS (conduction only).
  Forehead and scalp skin temperatures come from a Gagge two-node body model.

The page's "Sources and methods" section gives the full method and assumptions.

## Files

| File | Contents |
|---|---|
| `index.html`, `style.css` | Page and styling |
| `study.js` | Interface, condition scaling, baseline and skin model |
| `renderer.js` | WebGL renderer with a software fallback |
| `simulation-data.js` | Packed geometry and results (generated) |
| `tools/` | Python scripts that build `simulation-data.js` from the LS-DYNA and Fluent results (`rebuild.ps1` runs them; paths point to the local project folders) |
