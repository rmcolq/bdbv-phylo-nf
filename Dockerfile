FROM condaforge/miniforge3:latest

# BEAST X prerelease from GitHub (not available on conda). Override with --build-arg BEAST_VERSION=...
ARG BEAST_VERSION=v10.7.0-dev2

COPY environment.yml /tmp/environment.yml
RUN mamba env create -f /tmp/environment.yml && mamba clean -afy

RUN curl -fsSL -o /tmp/beast.tgz \
      "https://github.com/beast-dev/beast-mcmc/releases/download/${BEAST_VERSION}/BEAST_X_${BEAST_VERSION}.tgz" \
 && mkdir -p /opt/beast \
 && tar -xzf /tmp/beast.tgz -C /opt/beast --strip-components=1 \
 && rm /tmp/beast.tgz \
 && test -f /opt/beast/lib/beast.jar

# beast_cmd.py finds BEAST via `beast` on PATH ($BEAST_HOME/bin/beast and $BEAST_HOME/lib/beast.jar).
# The conda env provides Java, which the BEAST wrapper falls back to if it has no bundled JRE.
ENV BEAST_HOME=/opt/beast
ENV PATH=/opt/beast/bin:/opt/conda/envs/bdbv-phylo/bin:$PATH

ENV MPLCONFIGDIR="."

CMD ["/bin/bash"]
