# Virtual Lab Task: Calorimetry Experiment Design

Choose calorimetry experiments and use their simulated measurements to certify the operating response of two synthetic protein lots. Experiment choices affect both the observations and irreversible stock consumption.

**Task type:** Interactive simulated experimentation. **Source version:** 2.0.2.

All scientific specimens, measurements and instrument conditions are synthetic. These examples are not validated biological assays or clinical decision tools.

## Contents

- `TASK.md`: scientific task and required deliverable.
- `app/`: public scientific model, documentation and disclosed practice inputs where supplied.
- `Dockerfile`: the task's original dependency environment.

## Package status

| Stage | What to expect |
|---|---|
| On download | The image builds and the packaging check below initializes the disclosed practice case. The controller is an unimplemented starter. |
| After you implement `app/controller.py` | There is no public pass or fail check for a complete controller. |
| Private | The full controller evaluation. |

## Use

Build the environment with `docker build -t virtual-lab-thermodynamics .`. A clean build shows only that the dependencies install and the files are copied. The image's default command idles, so run the packaging check explicitly:

```sh
docker run --rm virtual-lab-thermodynamics python3 /app/campaign.py
```

It prints `Campaign ready` and the initial stock, then exits. It does not test a controller.

Implement `app/controller.py` using the JSON-lines contract in `TASK.md` and `app/SPEC.md`. `app/campaign.py` exposes `Campaign.start()` and `Campaign.batch(experiments)` for the disclosed practice case. Its command-line entry point only loads and initializes a campaign; the complete controller evaluation runs in the private verifier. The public simulator returns action-dependent measurements and stock state.

## Private reference result, 2026-10-24

This result depends on private files and cannot be reproduced from this checkout.

On 2026-10-24 this published repository was run end to end: with the private reference installed in `app/`, the private grader accepted all three campaigns (reward 1, about 10 minutes); the unchanged starter scored 0. Three historical reference runs of the source version also passed. These are local reference results in Docker, not blind solver results or platform approval.

## Reference and verifier

The reference solution, held-out cases and grading code remain private. The public package contains only the materials intended for participants.
