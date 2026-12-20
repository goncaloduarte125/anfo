# anfo

Anfo project, exercise 2 

| Notebook | Contents |
| --- | --- |
| `optimization.ipynb` | KKT system, visualization, Broyden's method |
| `quadratic_penalty.ipynb` | Quadratic penalty method (fixed and adaptive weights, SR1) |
| `augmented_lagrangian.ipynb` | Augmented Lagrangian with Newton and SR1 |

## Setup

Requires [uv](https://docs.astral.sh/uv/) and Python 3.10 or newer. From the project root:

```bash
uv sync
```

## Run

In VS Code, open a notebook and select the `.venv` interpreter as its kernel.

In the browser:

```bash
uv run --with jupyterlab jupyter lab
```

To run a notebook from the terminal and save its outputs in place:

```bash
uv run jupyter nbconvert --to notebook --execute --inplace optimization.ipynb
```
