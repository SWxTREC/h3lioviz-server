"""
A ParaView filter that converts cell data to point data on a grid that
covers all 360 degrees of longitude, joining the grid across 0/360.

Enlil's reader gives cell data on a grid whose first and last planes of
points in longitude are at the same place (0 and 360 degrees), but are
separate points. ParaView's Cell Data to Point Data gives each point the mean
of the cells that use it, so a point on the first plane gets the mean of the
cells east of it only, and the point on the last plane that of the cells west
of it only: two different colors at one place, which draws a line out from
the Sun at longitude 0. This filter gives both points the mean of the cells
on both sides, so the colors meet. Everywhere else its values are
ParaView's, to within rounding.

app.py loads this file as a ParaView plugin (pvs.LoadPlugin), which adds
the filter to paraview.simple under its label with the spaces taken out:
LongitudeWrappedCellDataToPointData, the class's own name.

The filter is a VTK algorithm written in Python: a subclass of
VTKPythonAlgorithmBase whose RequestData method fills the output, with
decorators that describe it to ParaView. ParaView's guide explains both:
https://docs.paraview.org/en/latest/ReferenceManual/pythonProgrammableFilter.html
(section "Python Algorithm").
"""

import numpy as np
from paraview.util.vtkAlgorithm import (
    VTKPythonAlgorithmBase,
    smdomain,
    smproperty,
    smproxy,
)
from vtkmodules.numpy_interface import dataset_adapter as dsa
from vtkmodules.util.numpy_support import numpy_to_vtk
from vtkmodules.vtkCommonCore import (
    VTK_DOUBLE,
    VTK_FLOAT,
    vtkInformation,
    vtkInformationVector,
)
from vtkmodules.vtkCommonDataModel import vtkStructuredGrid
from vtkmodules.vtkFiltersCore import vtkCellDataToPointData

# How far apart the first and last planes of points in longitude may be and
# still be taken as the same place, as an angle seen from the Sun [degrees].
# The run files store the cells' center longitudes as 32 bit floats, and the
# reader works out the planes of points from them, so on the runs h3lioviz
# serves the first plane is at 5e-8 degrees and the last at 359.99997, 3e-5
# degrees short of a full turn. 0.01 degrees allows over 300 times that, and
# is 1/400 of those runs' 4 degree longitude spacing.
TOLERANCE_DEG = 0.01


# The decorators describe the class to ParaView, which registers it as a
# filter when app.py loads this file. The filter's one input must be a
# structured grid, not a multiblock dataset of structured grids.
@smproxy.filter(label="Longitude Wrapped Cell Data To Point Data")
@smproperty.input(name="Input", port_index=0)
@smdomain.datatype(dataTypes=["vtkStructuredGrid"], composite_data_supported=False)
class LongitudeWrappedCellDataToPointData(VTKPythonAlgorithmBase):
    """
    Convert every cell array to a point array, as ParaView's Cell Data to
    Point Data does with "Process All Arrays" and "Pass Cell Data" on, but
    join the grid across longitude 0/360. Call it on the cell data of an
    Enlil run before slicing, so the slices show no line where the grid's
    edges meet.

    Each point gets the mean of the cells around it, as in ParaView's filter.
    On the first and last planes of points in longitude, the cells around it
    are those on both sides of 0/360. The output keeps the input's points
    and cell arrays. Unlike ParaView's filter, it does not copy a cell
    array's information keys (such as units) to the point array, which
    Enlil's reader does not set, or mark any point array as active.

    The input must be a structured grid as Enlil's reader gives it (see
    _why_not_wrappable). For any other structured grid the filter prints a
    warning and gives what ParaView's Cell Data to Point Data gives. ParaView
    refuses an input that is not a structured grid, and the filter then
    gives no output.
    """

    def __init__(self) -> None:
        super().__init__(
            nInputPorts=1,
            nOutputPorts=1,
            inputType="vtkStructuredGrid",
            outputType="vtkStructuredGrid",
        )
        # Why the last update fell back to ParaView's conversion (None if it
        # did not). A reason is printed only when it differs from this, so
        # one that lasts is not printed at every time step.
        self._fallback_reason = None

    def RequestData(
        self,
        request: vtkInformation,
        inInfo: tuple[vtkInformationVector, ...],
        outInfo: vtkInformationVector,
    ) -> int:
        """Fill the output for the current time step. ParaView's pipeline
        calls this when something shown needs the output and it is out of
        date: each time the time step changes, not when a slice moves or the
        color variable changes. It returns 1 for success."""
        # The input grid and the empty output grid, from the pipeline
        inp = vtkStructuredGrid.GetData(inInfo[0])
        out = vtkStructuredGrid.GetData(outInfo)
        reason = _why_not_wrappable(inp)
        if reason is not None:
            if reason != self._fallback_reason:
                print(
                    "Warning: LongitudeWrappedCellDataToPointData: "
                    f"{reason}; using ParaView's Cell Data to Point Data, "
                    "which does not join the grid across longitude 0/360"
                )
            self._fallback_reason = reason
            convert = vtkCellDataToPointData()
            convert.SetInputData(inp)
            convert.SetProcessAllArrays(True)
            convert.SetPassCellData(True)
            convert.Update()
            out.ShallowCopy(convert.GetOutput())
            return 1
        self._fallback_reason = None

        # The points and cell arrays pass through unchanged: a shallow copy
        # shares the input's arrays instead of copying their values
        out.ShallowCopy(inp)
        dims = [0, 0, 0]
        inp.GetDimensions(dims)
        cells = inp.GetCellData()
        for index in range(cells.GetNumberOfArrays()):
            array = cells.GetArray(index)
            # A numpy view of the VTK array's values, not a copy
            values = dsa.vtkDataArrayToVTKArray(array)
            # VTK orders cells with the grid's first axis (radius) fastest,
            # so in numpy's order the axes are longitude, latitude, radius
            grid = np.asarray(values).reshape(dims[2] - 1, dims[1] - 1, dims[0] - 1)
            point_values = _wrapped_cell_means(grid).astype(values.dtype)
            # deep=1 copies the values, so the new VTK array owns its memory
            # and does not rely on point_values staying alive
            point_array = numpy_to_vtk(point_values.ravel(), deep=1)
            point_array.SetName(array.GetName())
            out.GetPointData().AddArray(point_array)
        return 1


def _wrapped_cell_means(cells: np.ndarray) -> np.ndarray:
    """
    Return the point values of a grid of cell values: each point's value is
    the mean of the cells around it, with the first axis joined end to end.
    Inside the grid that is 8 cells; on its latitude and radius edges, fewer.

    Parameters
    ----------
    cells : np.ndarray
        Cell values, shape (longitude, latitude, radius)

    Returns
    -------
    np.ndarray
        Point values in float64, shape (longitude + 1, latitude + 1,
        radius + 1)
    """
    # Add a layer of cells on each side of the grid so every point has 8
    # cells around it. In longitude the layer is the cells across 0/360
    # (wrap), which joins the grid there. In latitude and radius it repeats
    # the outermost cells (edge), so a point on those edges gets the mean of
    # the real cells around it, which is what ParaView's filter gives there.
    means = np.pad(cells.astype(np.float64), ((1, 1), (0, 0), (0, 0)), mode="wrap")
    means = np.pad(means, ((0, 0), (1, 1), (1, 1)), mode="edge")
    # The mean of each pair of neighbors along one axis after another is the
    # mean of the 8 cells
    means = (means[:-1] + means[1:]) / 2
    means = (means[:, :-1] + means[:, 1:]) / 2
    return (means[:, :, :-1] + means[:, :, 1:]) / 2


def _why_not_wrappable(data: vtkStructuredGrid) -> str | None:
    """
    Check what the filter's wrapping relies on, before each conversion.

    Returns
    -------
    str or None
        Why the grid cannot be joined across longitude 0/360, or None if it
        can: it is 3D with no blanked points and no cell ghost array, every
        cell array is a floating point array with one value per cell (all
        that Enlil's reader gives), and the first and last planes of points
        along its last (slowest) axis are at the same place. On a spherical
        grid those planes are apart when that axis is not longitude, or does
        not go all the way around the Sun.
    """
    # The cell ghost array marks blanked cells as well as ghost cells, so a
    # grid with blanked cells has one. A grid with one is refused even when
    # it marks no cell: the array check below would refuse it too, as it is
    # not a floating point array, but would report it as a data array of the
    # wrong type.
    if data.HasAnyBlankPoints() or data.GetCellGhostArray() is not None:
        return "the grid has blanked points or a cell ghost array"
    dims = [0, 0, 0]
    data.GetDimensions(dims)
    if min(dims) < 2 or data.GetNumberOfPoints() != dims[0] * dims[1] * dims[2]:
        return (
            f"the grid's dimensions {dims} are not 3D, or it has no points or "
            "a number of points that does not match them"
        )
    cells = data.GetCellData()
    for index in range(cells.GetNumberOfArrays()):
        array = cells.GetAbstractArray(index)
        # RequestData reshapes each array to the grid's cells, which needs
        # exactly one value per cell
        if (
            array.GetDataType() not in (VTK_FLOAT, VTK_DOUBLE)
            or array.GetNumberOfComponents() != 1
            or array.GetNumberOfTuples() != data.GetNumberOfCells()
        ):
            return (
                f"cell array {array.GetName()} is not a floating point array "
                "with one value per cell"
            )

    # One row of points per plane of the last axis
    points = np.asarray(dsa.WrapDataObject(data).Points, dtype=np.float64)
    points = points.reshape(dims[2], -1, 3)
    gap = np.linalg.norm(points[0] - points[-1], axis=-1)
    # The tolerance angle [radians] times a point's distance from the Sun is
    # the distance that angle spans there
    allowed = np.radians(TOLERANCE_DEG) * np.linalg.norm(points[0], axis=-1)
    # Written so that a coordinate that is not a number fails the check too
    if not np.all(gap <= allowed):
        return (
            "the first and last planes of points along the grid's last axis are "
            "not at the same place, so that axis is not 360 degrees of longitude"
        )
    return None
