from typing import List

import numpy as np
from mat3ra.code.constants import Tolerance
from mat3ra.made.basis.coordinates import Coordinates

from ...convert import to_pymatgen
from ...third_party import PymatgenVoronoiInterstitialGenerator
from .crystal_site_analyzer import CrystalSiteAnalyzer


class VoronoiCrystalSiteAnalyzer(CrystalSiteAnalyzer):
    """
    Attributes:
       clustering_tol: Tolerance for clustering the Voronoi nodes.
       min_dist: Minimum distance between an interstitial and the nearest atom.
       ltol: Tolerance for lattice matching.
       stol: Tolerance for structure matching.
       angle_tol: Angle tolerance for structure matching.
    """

    clustering_tol: float = 0.5
    min_dist: float = 0.9
    ltol: float = 0.2
    stol: float = 0.3
    angle_tol: float = 5

    @property
    def voronoi_site_coordinate(self) -> List[float]:
        pymatgen_structure = to_pymatgen(self.material)

        voronoi_gen = PymatgenVoronoiInterstitialGenerator(
            clustering_tol=self.clustering_tol,
            min_dist=self.min_dist,
            ltol=self.ltol,
            stol=self.stol,
            angle_tol=self.angle_tol,
        )

        interstitials = list(voronoi_gen.generate(structure=pymatgen_structure, insert_species=["Si"]))

        if not interstitials:
            raise ValueError("No Voronoi interstitial sites found.")

        sites = [site for interstitial in interstitials for site in interstitial.equivalent_sites]
        coordinates = [Coordinates.to_standard_coordinate(site.frac_coords) for site in sites]
        distances = pymatgen_structure.lattice.get_all_distances(coordinates, [self.coordinate])[:, 0]
        candidates = np.flatnonzero(distances <= distances.min() + Tolerance.lengthAngstrom)
        return coordinates[min(candidates, key=lambda index: (coordinates[index], index))]
