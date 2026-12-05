# TrajMap web

Web interface for [TrajMap](https://github.com/matkozic/TrajMap), Matej Kožić's tool for viewing residue shifts from molecular dynamics simulations.

This is a development version.

## Run

```powershell
pip install -r requirements.txt
python run.py
python -m app.worker
```

Without the worker, jobs stay queued. The app is at http://127.0.0.1:5000.

## Tests

```powershell
pip install -r requirements-dev.txt
pytest
```
