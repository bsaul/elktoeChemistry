{
  description = "Elktoe Chemistry project flake";
  nixConfig = {
    bash-prompt = "elktoe> ";
  };
  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-25.05";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs = { self, nixpkgs, flake-utils }:
    flake-utils.lib.eachDefaultSystem (system: let
      pkgs = nixpkgs.legacyPackages.${system};

      # Define dependencies
      deps = with pkgs.rPackages; [
          dplyr ggplot2 readxl stringr changepoint magrittr purrr tidyr pracma
      ];

      # The R Package Derivation
      elktoeChemistry = pkgs.rPackages.buildRPackage {
        name = "elktoeChemistry";
        src = self;
        propagatedBuildInputs = deps;
      };

      # The Development/App Environment
      rEnv = pkgs.rWrapper.override{ packages = deps ++ (with pkgs.rPackages; [ 
          devtools rmarkdown knitr readr glue PeriodicTable languageserver
      ]); };

    in {
      # The Package Output
      packages.default = elktoeChemistry;

      devShells.default =  pkgs.mkShell {
        nativeBuildInputs = [ 

        ];
        buildInputs = [
          # pkgs.cmake
          pkgs.bashInteractive
          pkgs.harfbuzz
          pkgs.harfbuzz.dev
          pkgs.fribidi
          pkgs.fribidi.devdoc
          pkgs.freetype.dev
          pkgs.openssl.dev
          pkgs.libxml2.dev
          pkgs.util-linux 

          # Use the wrapper environment which includes R and all packages
          rEnv
        ];
      }; 

      apps.generate-csvs = {
        type = "app";
        program = "${pkgs.writeShellScriptBin "generate-csvs" ''
          mkdir -p data
          ${rEnv}/bin/Rscript -e 'devtools::load_all("."); rmarkdown::render("vignettes/preprocess_data.Rmd")'
        ''}/bin/generate-csvs";
      };

      apps.prepare-analysis = {
        type = "app";
        program = "${pkgs.writeShellScriptBin "prepare-analysis" ''
          mkdir -p data
          ${rEnv}/bin/Rscript -e 'devtools::load_all("."); rmarkdown::render("vignettes/prepare_analysis_data.Rmd")'
        ''}/bin/prepare-analysis";
      };

    });
}
