# WeedRobotOptimization

Dimensional synthesis of a Delta robot for mechanical weed extraction in rice
(Universidad del Norte, Barranquilla, Colombia).

The repository has two parts:

| Folder | Content | Language |
|---|---|---|
| repository root | **Preliminary design** of the prototype (M.Sc. thesis of I. P. Sampayo Gómez, Ref. [22] of the manuscript): maximum-volume cylinder in the reachable workspace, 8-N torque check, `GlobalSearch` optimization, kinematics and trajectory animation. See [`PRELIMINARY_DESIGN_NOTES.md`](PRELIMINARY_DESIGN_NOTES.md). | MATLAB |
| [`framework/`](framework/README.md) | **Task-to-geometry synthesis framework** of the manuscript prepared for *Mechanism and Machine Theory*: closed-form workspace slicing, transmission-qualified containment with the actuated-joint range, gravity-inclusive load model, synthesis maps, and the scripts that generate every table and figure. | Python |

Quick start for the framework:

```bash
cd framework
pip install -r requirements.txt
python scripts/run_all.py --quick      # a few minutes, coarse grids
python scripts/run_all.py              # full resolution (about 40 min)
```

The experimental data of Ref. [22] used by the framework (positioning readings, pull-force trials,
motion-study waypoints and digitized CAD torques) are in [`framework/data/`](framework/data/README.md).

## Licence and citation

The code is released under the MIT License ([`LICENSE`](LICENSE)); the data, results and figures under
CC BY 4.0 ([`LICENSE-DATA.md`](LICENSE-DATA.md)). The archived version of this repository is
cited as indicated in [`CITATION.cff`](CITATION.cff):

> Sanjuan, J., Muñoz, E., Romero, D. (2026). *WeedRobotOptimization: code and data for the
> task-to-geometry synthesis of Delta robots for mechanical weeding* (v1.0). Zenodo.
> https://doi.org/10.5281/zenodo.24971425
