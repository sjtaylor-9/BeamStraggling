FROM mambaorg/micromamba:latest

WORKDIR /app

# Create the Conda environment from environment.yaml
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yaml /tmp/environment.yaml
RUN micromamba install -y -n base -f /tmp/environment.yaml && \
    micromamba clean --all --yes

# Copy your Python scripts into the image
COPY --chown=$MAMBA_USER:$MAMBA_USER . /app

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "python3"]