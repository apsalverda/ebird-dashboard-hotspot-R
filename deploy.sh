#!/usr/bin/env bash
set -euo pipefail

{
  cd "$(dirname "$0")"

  # discard rendered changes if index.html is still tracked by git
  if git ls-files --error-unmatch index.html >/dev/null 2>&1; then
    git restore index.html
  fi

  git pull --ff-only
  quarto render index.qmd
  sudo systemctl restart shiny-server
  echo "Done: dashboard updated."
  exit
}