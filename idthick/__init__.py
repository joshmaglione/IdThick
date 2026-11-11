"""IdThick: representation zeta functions of forest quivers, for SageMath.

The local, topological, P-Igusa and reduced zeta functions of a poset P at n
(coarse or fine), computed by a C kernel and modular reconstruction or by
exact arithmetic; star and complete tree posets; the tree posets P_{m,idx};
and read-only access to the database of precomputed invariants. Everything
public is available from the top level.
"""

from .gen_functions_fast import (local_zeta_function, topological_zeta_function,
                                 P_Igusa, reduced_zeta_function)
from .gen_functions import bounded_P_partitions, clear_cache  
from .poset_families import star_poset, binary_tree_poset, kary_tree_poset
from .trees import tree_poset, tree_index, tree_posets, is_delta_chain
from .parallel import compute_many  
from .database import Database, set_database, database_info  
from ._reconstruct import ReconstructionError  

__version__ = "0.1.0"
