"""Asymmetric gable and broken-pitch lower envelopes."""

import numpy as np

from . import gable


class AsymmetricGable:
    """Two independent roof slopes rising from a common eave elevation."""

    PARAMETERS = ("orientation_radians", "eave_elevation", "left_pitch", "right_pitch")

    @staticmethod
    def candidates(context):
        for start, lower, upper in gable.candidates(context):
            yield [*start, 0.45], [*lower, 0.035], [*upper, context["max_slope"]]

    @staticmethod
    def planes(parameters, vertices):
        angle, elevation, left, right = parameters
        direction = np.array([-np.sin(angle), np.cos(angle)])
        projections = vertices @ direction
        return np.array(
            [
                np.r_[left * direction, elevation - left * projections.min()],
                np.r_[-right * direction, elevation + right * projections.max()],
            ]
        )


class BrokenPitch:
    """Steep lower and shallow upper planes for gambrel and mansard roofs."""

    PARAMETERS = (
        "orientation_radians",
        "eave_elevation",
        "upper_pitch",
        "pitch_increase",
        "break_fraction",
    )

    def __init__(self, hipped):
        self.hipped = hipped

    @staticmethod
    def candidates(context):
        for start, lower, upper in gable.candidates(context):
            yield (
                [*start[:2], 0.30, 0.7, 0.24],
                [*lower[:2], 0.025, 0.025, 0.10],
                [*upper[:2], 0.9, context["max_slope"] - 0.9, 0.42],
            )

    def planes(self, parameters, vertices):
        angle, elevation, shallow, delta, fraction = parameters
        steep = shallow + delta
        cross = np.array([-np.sin(angle), np.cos(angle)])
        axes = (
            [cross, np.array([np.cos(angle), np.sin(angle)])]
            if self.hipped
            else [cross]
        )
        run = fraction * min(np.ptp(vertices @ axis) for axis in axes)
        planes = []
        for axis in axes:
            projections = vertices @ axis
            low, high = projections.min(), projections.max()
            planes.extend(
                [
                    np.r_[steep * axis, elevation - steep * low],
                    np.r_[-steep * axis, elevation + steep * high],
                    np.r_[shallow * axis, elevation - shallow * low + delta * run],
                    np.r_[-shallow * axis, elevation + shallow * high + delta * run],
                ]
            )
        return np.asarray(planes)
