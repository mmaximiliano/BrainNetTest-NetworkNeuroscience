FROM ubuntu:24.04@sha256:562111b88caa79c71391c0c4d3c2114a7d5c35915c20561fd893cb1e07929e6b

# Use the study's Ubuntu packages, reference BLAS and fonts.
RUN apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    fonts-texgyre r-base-core r-cran-ggplot2 r-cran-igraph r-cran-jsonlite \
    r-cran-matrixstats r-cran-patchwork && rm -rf /var/lib/apt/lists/*

COPY reproducir_paper/paquete/BrainNetTest_0.3.0.tar.gz /tmp/
RUN R CMD INSTALL /tmp/BrainNetTest_0.3.0.tar.gz && rm /tmp/BrainNetTest_0.3.0.tar.gz
RUN Rscript --vanilla -e 'expected <- c(BrainNetTest="0.3.0", ggplot2="3.4.4", igraph="1.6.0", jsonlite="1.8.8", matrixStats="1.2.0", patchwork="1.2.0"); stopifnot(getRversion() == "4.3.3", all(vapply(names(expected), function(p) as.character(packageVersion(p)), "") == expected))'

# Render accented text and table symbols while retaining the paper's sort order.
ENV LANG=C.UTF-8 LC_COLLATE=C
WORKDIR /paper/reproducir_paper
