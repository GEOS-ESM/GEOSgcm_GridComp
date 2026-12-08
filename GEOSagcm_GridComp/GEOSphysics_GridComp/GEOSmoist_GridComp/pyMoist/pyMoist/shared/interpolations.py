"""Shared vertical interpolation stencils used by moist physics diagnostics."""

from ndsl.dsl.gt4py import BACKWARD, FORWARD, computation, interval, max, min
from ndsl.dsl.typing import BoolFieldIJ, Float, FloatField, FloatFieldIJ


def cs_prof(
    center_values: FloatField,
    layer_thickness: FloatField,
    edge_values: FloatField,
    recurrence_coefficient: FloatField,
):
    """Estimate a field's value at each vertical layer boundary.

    Atmospheric model data is usually stored at the middle of each layer. This
    routine uses the values in neighboring layer centers and their thicknesses
    to estimate values at the interfaces between layers. The reconstruction
    follows GEOS's ``cs_prof`` piecewise-parabolic method and limits estimates
    near sharp peaks and dips to avoid introducing new extremes.

    Args:
        center_values (FloatField): Input values at layer centers.
        layer_thickness (FloatField): Positive thickness of each vertical layer.
        edge_values (FloatField): Output values at layer interfaces; also used as temporary
            storage while the reconstruction is calculated.
        recurrence_coefficient (FloatField): Temporary workspace for the reconstruction.
    """
    with computation(FORWARD), interval(0, 1):
        grid_ratio = layer_thickness[0, 0, 1] / layer_thickness
        beta = grid_ratio * (grid_ratio + 0.5)
        edge_values = (2.0 * grid_ratio * (grid_ratio + 1.0) * center_values + center_values[0, 0, 1]) / beta
        recurrence_coefficient = (1.0 + grid_ratio * (grid_ratio + 1.5)) / beta

    with computation(FORWARD), interval(1, -1):
        grid_ratio = layer_thickness[0, 0, -1] / layer_thickness
        beta = 2.0 + 2.0 * grid_ratio - recurrence_coefficient[0, 0, -1]
        edge_values = (3.0 * (center_values[0, 0, -1] + grid_ratio * center_values) - edge_values[0, 0, -1]) / beta
        recurrence_coefficient = grid_ratio / beta

    with computation(BACKWARD), interval(-1, None):
        grid_ratio = layer_thickness[0, 0, -2] / layer_thickness[0, 0, -1]
        a_bottom = 1.0 + grid_ratio * (grid_ratio + 1.5)
        edge_values = (2.0 * grid_ratio * (grid_ratio + 1.0) * center_values[0, 0, -1] + center_values[0, 0, -2] - a_bottom * edge_values[0, 0, -1]) / (
            grid_ratio * (grid_ratio + 0.5) - a_bottom * recurrence_coefficient[0, 0, -1]
        )

    with computation(BACKWARD), interval(0, -1):
        edge_values = edge_values - recurrence_coefficient * edge_values[0, 0, 1]

    # cs_prof: q(:,2) constraint (first interior edge; zero-based interval 1:2).
    with computation(FORWARD), interval(1, 2):
        edge_values = min(edge_values, max(center_values[0, 0, -1], center_values))
        edge_values = max(edge_values, min(center_values[0, 0, -1], center_values))

    # The original routine reuses the recurrence workspace for center slopes.
    with computation(FORWARD), interval(1, -1):
        recurrence_coefficient = center_values - center_values[0, 0, -1]

    # Interior edge monotonicity/local-extrema constraints.
    with computation(FORWARD), interval(2, -2):
        if recurrence_coefficient[0, 0, -1] * recurrence_coefficient[0, 0, 1] > 0.0:
            edge_values = min(edge_values, max(center_values[0, 0, -1], center_values))
            edge_values = max(edge_values, min(center_values[0, 0, -1], center_values))
        elif recurrence_coefficient[0, 0, -1] > 0.0:
            edge_values = max(edge_values, min(center_values[0, 0, -1], center_values))
        else:
            edge_values = min(edge_values, max(center_values[0, 0, -1], center_values))

    # Bottom edge constraint.
    with computation(FORWARD), interval(-2, -1):
        edge_values = min(edge_values, max(center_values[0, 0, -1], center_values))
        edge_values = max(edge_values, min(center_values[0, 0, -1], center_values))


def cs_interpolator(
    center_values: FloatField,
    reconstructed_edges: FloatField,
    edge_height: FloatField,
    target_height: Float,
    interpolated_value: FloatFieldIJ,
    lower_bound: Float,
):
    """Estimate a vertically varying field at one requested height.

    reconstructed_edges should first be calculated from center_values
    with cs_prof. For a target between two interfaces, this routine
    evaluates the smooth parabolic curve through that layer. If the target is
    above or below the supplied vertical range, it uses the nearest endpoint value
    instead. The returned value is never less than lower_bound.

    Args:
        center_values (FloatField): Input field values at layer centers.
        reconstructed_edges (FloatField): Values at the layer interfaces, typically from
            :func:`cs_prof`.
        edge_height (FloatField): Height above the surface for each layer interface.
        target_height (Float): Height at which to estimate the field.
        interpolated_value (FloatFieldIJ): Output field containing one value per column.
        lower_bound (Float): Minimum allowed output value.
    """
    with computation(FORWARD), interval(0, 1):
        found: BoolFieldIJ = False
        # If target is above the model top, use the top edge value.
        interpolated_value = max(lower_bound, reconstructed_edges)

    with computation(FORWARD), interval(0, -1):
        top_height = edge_height
        bottom_height = edge_height[0, 0, 1]
        if not found and target_height <= top_height and target_height >= bottom_height:
            curvature = 3.0 * (2.0 * center_values - (reconstructed_edges + reconstructed_edges[0, 0, 1]))
            fraction = (top_height - target_height) / (top_height - bottom_height)
            interpolated_value = max(
                lower_bound,
                reconstructed_edges + fraction * (reconstructed_edges[0, 0, 1] - reconstructed_edges + curvature * (1.0 - fraction)),
            )
            found = True

    with computation(BACKWARD), interval(-1, None):
        bottom_height = edge_height[0, 0, -1]
        if not found and target_height <= bottom_height:
            interpolated_value = max(lower_bound, reconstructed_edges[0, 0, -1])
