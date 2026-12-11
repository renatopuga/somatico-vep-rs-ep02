#!/usr/bin/env bash
# Execute na raiz do projeto em uma sessão Linux x86_64 (Colab CPU).
set -euo pipefail
mkdir -p trabalho
nome=vep-1.0.0-x86_64-unknown-linux-gnu-v2
cd trabalho
curl --fail --location --retry 2 "https://github.com/natera-open-source/vep-rs/releases/download/v1.0.0/$nome.tar.gz" -o "$nome.tar.gz"
echo "530957d23930af7aec78c381fb8e73072cb7004dc9433541a25c68f238c2c42d  $nome.tar.gz" | sha256sum -c -
tar xzf "$nome.tar.gz"
