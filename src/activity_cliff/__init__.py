"""Activity-cliff evaluation: measuring what the cliff-RMSE metric actually measures.

Sub-packages
------------
``data``         benchmark acquisition, hash verification and the whole-dataset audit
``experiments``  model families that produce result cells (fingerprint, representation,
                 difficulty, graph) and the frozen-evaluation driver
``analysis``     read-outs, statistical inference and the selection-conditioning theory
``audit``        the independent verification pass over the stored artefacts
``figures``      figure generation from stored tables

Shared library
--------------
``common``             featurisation, partitioning, metrics and conformal quantiles
``cluster_statistics`` the cluster bootstrap over shared-molecule target clusters
"""

__version__ = "1.0.0"
