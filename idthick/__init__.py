"""IdThick: representation zeta functions of forest quivers, for SageMath.

The local, topological, P-Igusa and reduced zeta functions of a poset P at n
(coarse or fine), computed by a C kernel and modular reconstruction or by
exact arithmetic; Poincare polynomials of quiver Grassmannians of forest
quivers; the tree posets P_{m,idx}; and read-only access to the database of
precomputed invariants. Everything public is available from the top level.
"""

from .gen_functions_fast import (local_zeta_function, topological_zeta_function,
                                 P_Igusa, reduced_zeta_function, euler_ringel_form)
from .gen_functions import lattice_points, lattice_point_tuples, clear_cache  
from .Grassmannians import (path_quiver, zigzag_quiver, star_quiver,  
                            dual_star_quiver, binary_tree_quiver, kary_tree_quiver,
                            networkx_to_poset, poset_to_networkx,
                            quiver_grassmannian_poincare_polynomial)
from .trees import (tree_poset, tree_index, tree_posets, tree_posets_up_to,  
                    poset_from_arcs, is_tree_poset, is_delta_chain, TREE_POSET_COUNTS)
from .parallel import compute_many  
from .database import Database, set_database, database_info  
from ._kernel import build as build_kernel  
from ._reconstruct import ReconstructionError  

__version__ = "0.1.0"
