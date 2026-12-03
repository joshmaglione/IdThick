"""IdThick: representation zeta functions of forest quivers for SageMath.

The local, topological, P-Igusa and reduced zeta functions of a poset P at n, 
computed by a C kernel and modular reconstruction or by exact arithmetic; star 
and complete graphical tree posets; the graphical tree posets P_{m,idx}; and 
read-only access to the database of precomputed invariants. Everything public 
is available from the top level.
"""

from importlib.util import find_spec as _find_spec

if _find_spec("sage") is None:
    raise ImportError("IdThick needs SageMath: install it into Sage with "
                      "'sage -pip install idthick' and import it from Sage")

from .zeta_functions import (local_zeta_function, topological_zeta_function,
                             forest_P_Igusa, reduced_zeta_function)
from .P_partitions import bounded_P_partitions, clear_cache
from .trees import (tree_poset, tree_index, tree_posets, is_delta_chain,
                    star_poset, binary_tree_poset, kary_tree_poset)
from .parallel import compute_many
from .database import Database, set_database, database_info, download_database
from ._reconstruct import ReconstructionError

__version__ = "1.0"
