# hash:sha256:8b3fe41efa98d97d12b72757ef95b16acc768e2c359c57f546e8bad1fa2a6446
ARG REGISTRY_HOST
FROM $REGISTRY_HOST/codeocean/scworkflow_extraction:latest

ARG DEBIAN_FRONTEND=noninteractive
ARG GIT_ASKPASS
COPY git-askpass /

ARG RCACHE_OPTIONS
RUN echo $RCACHE_OPTIONS >> $(Rscript -e 'cat(R.home())')/etc/Rprofile.site
RUN Rscript -e 'remotes::install_version("optparse", "1.7.5")'
