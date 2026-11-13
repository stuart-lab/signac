FROM rocker/r-ver:4.5
LABEL org.opencontainers.image.authors="Tim Stuart <stuartt@a-star.edu.sg>"

ARG bioc_ver=3.22

RUN apt-get clean all && \
	apt-get update && \
	apt-get upgrade -y && \
	apt-get install -y \
		libhdf5-dev \
		libcurl4-gnutls-dev \
		libssl-dev \
		libxml2-dev \
		libpng-dev \
		libxt-dev \
		zlib1g-dev \
		libbz2-dev \
		liblzma-dev \
		libglpk40 \
		libgit2-dev \
		libgsl-dev \
	&& apt-get clean all && \
	apt-get purge

# external tools: fragtk (FeatureMatrix, GeneActivity, ATACqc) and MACS3
# (CallPeaks)
RUN apt-get update && \
	apt-get install -y curl cmake python3-venv python3-dev && \
	apt-get clean all
RUN curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
ENV PATH="/root/.cargo/bin:/opt/macs3/bin:${PATH}"
RUN cargo install fragtk --locked
RUN python3 -m venv /opt/macs3 && /opt/macs3/bin/pip install --no-cache-dir macs3

# RcppArmadillo no longer supports C++11, which some Bioconductor packages
# still request (motifmatchr, chromVAR). Compile those as C++17 instead
RUN mkdir -p /root/.R && echo "CXX11STD = -std=gnu++17" >> /root/.R/Makevars

RUN Rscript -e "install.packages(c('BiocManager', 'remotes'));"
RUN Rscript -e "BiocManager::install(version = '${bioc_ver}')"
RUN Rscript -e "setRepositories(ind=1:3); install.packages('Seurat', dependencies=TRUE)"

# install Signac from the repository the image is built from, so the image
# matches the checked-out version rather than the release on CRAN
COPY . /tmp/signac
RUN Rscript -e "setRepositories(ind=1:3); remotes::install_local('/tmp/signac', dependencies=TRUE, upgrade='never')" && \
	rm -rf /tmp/signac

CMD [ "R" ]
