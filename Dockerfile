# Build the Asgard R package in the version of R used for the Cheaha setup.
FROM rocker/rstudio:4.4.1

LABEL org.opencontainers.image.title="Asgard" \
      org.opencontainers.image.description="Asgard single-cell drug repurposing environment" \
      org.opencontainers.image.source="https://github.com/lanagarmire/Asgard"

ENV DEBIAN_FRONTEND=noninteractive \
    BIOC_VERSION=3.20 \
    R_LIBS_SITE=/usr/local/lib/R/site-library \
    R_REMOTES_NO_ERRORS_FROM_WARNINGS=true

# System libraries used by cmapR, Seurat, and their compiled dependencies.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        libbz2-dev \
        libcurl4-openssl-dev \
        libfontconfig1-dev \
        libfreetype6-dev \
        libfribidi-dev \
        libglpk40 \
        libharfbuzz-dev \
        libhdf5-dev \
        libjpeg-dev \
        libpng-dev \
        libssl-dev \
        libtiff5-dev \
        libxml2-dev \
        liblzma-dev \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# cmapR and limma are Bioconductor dependencies. Seurat and Asgard's optional
# single-cell annotation packages are installed so the image supports the
# documented workflow, not only package loading.
RUN Rscript --vanilla -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); install.packages("BiocManager"); BiocManager::install(version = Sys.getenv("BIOC_VERSION"), ask = FALSE, update = FALSE); BiocManager::install(c("cmapR", "limma", "SingleR", "celldex"), ask = FALSE, update = FALSE); install.packages(c("Seurat", "SeuratObject", "cowplot", "dplyr"))'

WORKDIR /home/rstudio/Asgard
COPY . .

# Install the checked-out package and fail the image build if its imports or
# exported API cannot be loaded.
RUN R CMD INSTALL --no-multiarch --with-keep.source . \
    && Rscript --vanilla -e 'library(Asgard); stopifnot(packageVersion("Asgard") == "1.0.0"); stopifnot(all(c("GetDrug", "GetDrugRef", "PrepareReference", "DrugScore", "TopDrug") %in% getNamespaceExports("Asgard"))); cat("ASGARD_IMAGE_READY\n")'

# Keep the Rocker RStudio Server entrypoint and default command intact.
COPY --chmod=0755 docker/cluster /usr/local/bin/cluster
WORKDIR /home/rstudio
