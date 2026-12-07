# Note: importing the package with "import karstnet as kn"
# allows to access:

# - kn.__version__ : version (string) defined in karstnet._version.py
from ._version import __version__

# - kn.<...> : all stuff defined in karstnet/base.py (e.g. the main class: kn.KGraph)
from .base import *

# - all other modules
# - kn.<module>.<...> : all stuff defined in karstnet/<module>.py (e.g. kn.utils.<...> : all stuff defined in karstnet/utils.py)
from . import clean
from . import geom
from . import io_func
from . import misc
from . import tools
from . import utils
from . import view

