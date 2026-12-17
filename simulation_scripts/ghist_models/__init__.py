"""
GHIST 2025 custom demographic models, registered into the stdpopsim catalog.

Importing this package registers every GHIST 2025 model with stdpopsim, so that
``stdpopsim.get_species("DroMel").get_demographic_model(...)`` finds them without
a patched stdpopsim install:

    import ghist_models
    import stdpopsim

    species = stdpopsim.get_species("DroMel")
    model = species.get_demographic_model("SplitMig_final_20kPop")

``ghist_models.registered_models()`` lists the ids this package adds.
"""

from . import dromel_2025  # noqa: F401  (registration happens on import)

__all__ = ["registered_models", "dromel_2025"]


def registered_models():
    """Ids of the GHIST models this package registers, in catalog order."""
    import stdpopsim

    stock = {"African3Epoch_1S16", "OutOfAfrica_2L06"}
    species = stdpopsim.get_species("DroMel")
    return [m.id for m in species.demographic_models if m.id not in stock]
