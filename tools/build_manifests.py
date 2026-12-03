"""The PhLynx manifests: now physiome_modules_testing/manifests.py (python -m physiome_modules_testing.manifests); kept for old commands."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from physiome_modules_testing.manifests import main  # noqa: E402

if __name__ == '__main__':
    main()
