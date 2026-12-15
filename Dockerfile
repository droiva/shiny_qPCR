FROM rocker/r-ver:4.6.0

# Lightweight system dependencies for CRAN packages and Cairo graphics (PNG/PDF/SVG)
RUN apt-get update -y && apt-get install -y --no-install-recommends \
    make \
    pkg-config \
    zlib1g-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libcairo2-dev \
    libpng-dev \
    libicu-dev \
    libuv1-dev \
    && rm -rf /var/lib/apt/lists/*

# Install required CRAN packages (using rocker's default P3M repo) and fail if any are missing
RUN Rscript -e ' \
    pkgs <- c("shiny", "bslib", "dplyr", "tidyr", "readr", "readxl", "ggplot2", "plotly", "broom", "DT", "openxlsx"); \
    install.packages(pkgs, Ncpus = parallel::detectCores()); \
    missing <- setdiff(pkgs, rownames(installed.packages())); \
    if (length(missing) > 0) stop("Failed to install packages: ", paste(missing, collapse = ", ")) \
'

WORKDIR /srv/shiny-server

# Copy Shiny app
COPY app.R /srv/shiny-server/app.R
COPY R/ /srv/shiny-server/R/

EXPOSE 3838
CMD ["R", "-e", "shiny::runApp('/srv/shiny-server', host='0.0.0.0', port=3838)"]
