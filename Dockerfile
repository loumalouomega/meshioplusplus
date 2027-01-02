# Container images of meshio++ (doc/installation.md#container-images):
#
#   docker build -t meshioplusplus-mcp .                  the MCP server (the default)
#   docker build -t meshioplusplus --target tools .       the command line and Python
#
# Both install the released wheels from PyPI, so VERSION names a release. To use
# wheels of your own, give their directory as a build context:
#   docker build --build-context wheels=dist --build-arg VERSION=<theirs> .
# wheels.yml builds and pushes both on a release tag.
ARG PYTHON=3.12

# Empty here; `--build-context wheels=DIR` takes its place.
FROM scratch AS wheels

FROM python:${PYTHON}-slim AS base
LABEL org.opencontainers.image.source="https://github.com/loumalouomega/meshioplusplus" \
      org.opencontainers.image.documentation="https://loumalouomega.github.io/meshioplusplus/" \
      org.opencontainers.image.licenses="MIT"
RUN useradd --create-home --uid 1000 mesh && install -d -o mesh -g mesh /data
WORKDIR /data

FROM base AS tools
ARG VERSION=23.1.1
RUN --mount=type=bind,from=wheels,target=/wheels \
    pip install --no-cache-dir --find-links /wheels \
        "meshioplusplus[all,occt,netgen,mmg,manifold]==${VERSION}"
USER mesh
ENTRYPOINT ["meshioplusplus"]
CMD ["--help"]

FROM base AS mcp
ARG VERSION=23.1.1
# The MCP registry checks that the image is ours by this label.
LABEL io.modelcontextprotocol.server.name="io.github.loumalouomega/meshioplusplus"
RUN --mount=type=bind,from=wheels,target=/wheels \
    pip install --no-cache-dir --find-links /wheels \
        "meshioplusplus[mcp,dashboard]==${VERSION}" h5py netCDF4
COPY packages/mcp/healthcheck.py /usr/local/lib/meshioplusplus-healthcheck.py
ENV MESHIOPLUSPLUS_MCP_ROOT=/data PYTHONUNBUFFERED=1
USER mesh
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s \
    CMD ["python", "/usr/local/lib/meshioplusplus-healthcheck.py"]
ENTRYPOINT ["meshioplusplus-mcp"]
