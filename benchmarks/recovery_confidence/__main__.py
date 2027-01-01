import sys

from . import main

try:
    main()
except (ValueError, OSError) as error:
    sys.exit(str(error))
