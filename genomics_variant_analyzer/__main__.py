"""Allow ``python -m genomics_variant_analyzer ...``."""
from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
