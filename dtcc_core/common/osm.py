"""Default direction rules shared by OSM loading and routing."""


def implies_oneway(highway, junction):
    """Return whether the road tags imply one-way travel without an override."""
    return highway == "motorway" or junction == "roundabout"
