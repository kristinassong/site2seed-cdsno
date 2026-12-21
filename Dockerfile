# Image for every process of site2seed-cdsno: the tools pinned in environment.yml.
# Build from the pipeline folder:  docker build -t site2seed-cdsno:0.1.0 .
# Keep the tag in step with manifest.version and process.container in nextflow.config.
FROM mambaorg/micromamba:2.0.5

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml

# procps gives Nextflow the ps it needs for its trace and report
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba install -y -n base -c conda-forge procps-ng \
    && micromamba clean -a -y

# Put the tools on PATH without the entrypoint's activation, since Nextflow runs its own command
ENV PATH=/opt/conda/bin:$PATH
