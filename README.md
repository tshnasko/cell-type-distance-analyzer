# Running the SVG Analysis Code with Docker

This project can be run inside Docker so you do not need to install Python dependencies manually on the host machine.

## 1) Install Docker

Install Docker first using the official Docker documentation:

- Official Docker install page: https://docs.docker.com/get-started/get-docker/

After installing Docker, start Docker Desktop (Mac/Windows) or make sure the Docker service is running (Linux).

You can verify the installation with:

```bash
docker --version
```

---

## 2) Project layout

- Sample input files are in the `inputs/` directory.
- Sample output files are in the `outputs/` directory.
- Main entrypoint is `main.py`.
- Batch runner is `run_all.sh`.

The main script accepts either:

- `--svg <path-to-svg>`
- or `--svg-zip <path-to-zip>`

and requires:

- `--case-id <case_id>`

It also optionally accepts:

- `--config <path-to-config.yaml>`

The batch script usage is:

```bash
bash run_all.sh <input_dir> <config_file> <IMMUNO|RNA>
```

---

## 3) Files needed for Docker

Use these files in the project root:

- `Dockerfile`
- `requirements.updated.txt`

If you want, you can rename `requirements.updated.txt` to `requirements.txt`, but the Dockerfile below already uses `requirements.updated.txt` directly.

---

## 4) Build the Docker image

From the project root, run:

```bash
docker build -t snc-svg-analysis .
```

This creates a Docker image named `snc-svg-analysis`.

---

## 5) Run the container interactively

To open a shell inside the container:

```bash
docker run --rm -it -v "$PWD:/app" snc-svg-analysis bash
```

Notes:

- `--rm` removes the container after it exits.
- `-it` gives you an interactive terminal.
- `-v "$PWD:/app"` mounts your current project folder into the container at `/app`.

---

## 6) Run a single SVG file

Example:

```bash
docker run --rm \
  -v "$PWD:/app" \
  snc-svg-analysis \
  python src/snc_analysis/main.py --svg inputs/immuno_analysis/sample.svg --case-id SAMPLE_001 --config config/config.yaml
```

If your input is a zip file instead of an SVG:

```bash
docker run --rm \
  -v "$PWD:/app" \
  snc-svg-analysis \
  python src/snc_analysis/main.py --svg-zip inputs/immuno_analysis/sample.zip --case-id SAMPLE_001 --config config.yaml
```

Outputs will be written under:

```bash
outputs/data/processed_v3_1/immuno_analysis/
```

because the project directory is mounted into the container.

---

## 7) Run the batch script

Example for IMMUNO SVG files in `inputs/`:

```bash
docker run --rm \
  -v "$PWD:/app" \
  snc-svg-analysis \
  bash scripts/run_all.sh inputs/immuno_analysis config/config.yaml IMMUNO
```

Example for RNA mode:

```bash
docker run --rm \
  -v "$PWD:/app" \
  snc-svg-analysis \
  bash scripts/run_all.sh inputs/rna_scope config.yaml RNA
```

This will:

- process all matching SVG files in the input directory
- write per-case outputs to `outputs/data/processed_v3_1/immuno_analysis/`
- write a QC summary file named `qc_summary.csv`

---

## 8) Common Docker commands

### Build image

```bash
docker build -t snc-svg-analysis .
```

### List local images

```bash
docker images
```

### Run a command in the image

```bash
docker run --rm -v "$PWD:/app" snc-svg-analysis python main.py --help
```

### Open a bash shell in the container

```bash
docker run --rm -it -v "$PWD:/app" snc-svg-analysis bash
```

### Remove an image

```bash
docker rmi snc-svg-analysis
```

---

## 9) Recommended workflow

1. Install Docker from the official Docker docs.
2. Place the project files, `Dockerfile`, and `requirements.updated.txt` in the project root.
3. Keep sample SVGs in `inputs/`.
4. Build the image:

```bash
docker build -t snc-svg-analysis .
```

5. Run either a single SVG:

```bash
docker run --rm -v "$PWD:/app" snc-svg-analysis python main.py --svg inputs/sample.svg --case-id SAMPLE_001 --config config.yaml
```

6. Or run the batch pipeline:

```bash
docker run --rm -v "$PWD:/app" snc-svg-analysis bash run_all.sh inputs config.yaml IMMUNO
```

7. Check generated files in `outputs/`.

---

## 10) Included Docker files

### `requirements.txt`

```txt
numpy
pandas
Pillow
PyYAML
matplotlib
svgpathtools
svgwrite
statsmodels
```

### `Dockerfile`

```dockerfile
FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg

WORKDIR /app

COPY requirements.txt /app/requirements.txt
RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir -r /app/requirements.txt

COPY . /app

CMD ["python", "main.py", "--help"]
```

