import datetime
import json
import math
import pathlib
import os
import re
import subprocess
import shutil

import paraview.simple as pvs
from paraview import servermanager
from paraview.web import protocols as pv_protocols
from wslink import register as exportRpc

# For using additional packages not included with pvpython
import paraview.web.venv

import models
import satellite
import slice
from display import LazyDisplay, color_by


# TODO: Try and use faster plugins where possible
#       Investigate the use of various speedups. FlyingEdges3D requires image datasets
# pvs.LoadDistributedPlugin("AcceleratedAlgorithms", remote=False, ns=globals())
# contour = simple.Contour(Input=reader) # Default filter => no plugin but slow
# pvs.Contour = FlyingEdges3D  # Faster processing => make it interactive

# Global definitions of variables
# Range for each lookup table
LUT_RANGE = {
    "velocity": [300, 900],
    "density": [0, 30],
    "pressure": [0, 10],
    "temperature": [1e4, 1e6],
    "b": [-10, 10],
    "bx": [-10, 10],
    "by": [-10, 10],
    "bz": [-10, 10],
    "dp": [0, 1],
}

# Control points for the opacity mapping
# Can be either 2 or 3 values
# 2: Min/max opacity corresponding to the min/max data
# 3: Min, middle, max opacity corresponding to min/center/max data
OPACITY_VALUES = {
    "velocity": [0.2, 0.9],
    "density": [0.2, 0.9],
    "pressure": [0.2, 0.9],
    "temperature": [0.2, 0.9],
    "b": [0.9, 0.2, 0.9],
    "bx": [0.9, 0.2, 0.9],
    "by": [0.9, 0.2, 0.9],
    "bz": [0.9, 0.2, 0.9],
    "dp": [0.2, 0.9],
}

# Default colormaps to use for the variables
DEFAULT_CMAP = {
    "velocity": "WSA-Enlil",
    "density": "WSA-Enlil",
    "pressure": "WSA-Enlil",
    "temperature": "Inferno (matplotlib)",
    "b": "Cool to Warm",
    "bx": "Cool to Warm",
    "by": "Cool to Warm",
    "bz": "Cool to Warm",
    "dp": "Plasma (matplotlib)",
}

# ParaView 6 names these presets without the " (matplotlib)" suffix. The
# frontend still sends the old names, so translate them before applying.
PRESET_RENAMES = {
    "Inferno (matplotlib)": "Inferno",
    "Plasma (matplotlib)": "Plasma",
    "Viridis (matplotlib)": "Viridis",
}

VARIABLE_LABEL = {
    "velocity": "Velocity (km/s)",
    "density": "Density (r$^2$N/cm$^3$)",
    "pressure": "Ram pressure (r$^2$N/m$^3$ * km$^2$/s$^2$)",
    "temperature": "Temperature (K)",
    "b": "Br (nT)",
    "bx": "Bx (nT)",
    "by": "By (nT)",
    "bz": "Bz (nT)",
    "dp": "Cloud tracer (-)",
}

STORAGE_SPACE_CUTOFF_GIB = 5

# A run id becomes one directory name under the data directory and one S3
# prefix (copied with s5cmd, which treats *, ? and [ as wildcards), so allow
# only characters that are safe in both, and no "." or ".." on their own
RUN_ID_PATTERN = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")

# The model classes for each simulation program
MODELS = {"enlil": models.Enlil, "euhforia": models.Euhforia}

# What is visible when a run is first loaded: what the h3lioviz frontend shows
# by default (its LAYER_FORM_DEFAULT_VALUES, with the CME and the threshold
# off), which it sets right after loading a run.
# Displays are only created when first shown (see display.LazyDisplay), so
# nothing is built only to be hidden again. The color bar is not a geometry
# display; it stays hidden until the client turns it on.
INITIAL_VISIBILITY = {
    "lon_slice": True,
    "lon_streamlines": False,
    "lat_slice": True,
    "lat_streamlines": False,
    "radial_slice": False,
    "cme": False,
    "cme_contours": False,
    "threshold": False,
    "logo": False,
    "satellites": False,
    "sat_fieldlines": False,
}

# The time stamp's lower left corner, as fractions of the view's width and
# height. It sits above the bottom edge because the h3lioviz frontend can draw
# two smaller lines under it on captured images.
TIME_TEXT_POSITION = [0.01, 0.065]
# The bottom edge of the orientation axes' area, as a fraction of the view's
# height: above the time stamp
AXES_BOTTOM = 0.1
# Text sizes as fractions of the view's height, so that the text takes the
# same share of an image of any size. In a view 770 pixels high they give the
# sizes in pixels that were fixed before: 18 for the time stamp, 16 for the
# color bar and 14 for the satellites' labels.
TIME_TEXT_SIZE = 0.0235
# The size of the color bar's title and labels, and the bar's thickness
COLORBAR_SIZE = 0.021
# The size of the satellites' labels
SATELLITE_LABEL_SIZE = 0.0182
# The color bar's length, as a fraction of the view's height
COLORBAR_LENGTH = 0.5
# The color bar's left edge, as a fraction of the view's width from the left
COLORBAR_LEFT = 0.96

pvs.ImportPresets("/pvw/server/assets/cmap-WSA-Enlil.json")
# Adds the filter in longitude_wrapped_point_data.py to paraview.simple, as
# pvs.LongitudeWrappedCellDataToPointData. The plugin loads in this pvpython
# process, which runs the pipeline itself, as there is no separate pvserver.
# remote=False asks for that; remote=True, the default, would do the same on
# a connection that is not remote.
pvs.LoadPlugin("/pvw/server/longitude_wrapped_point_data.py", remote=False)


def _finite_number(value):
    """True for an int or float (not a bool) that is a finite float."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(float(value))
    except OverflowError:
        # An int too large for a float
        return False


class App(pv_protocols.ParaViewWebProtocol):
    def __init__(self, dirname):
        """
        Heliosphere 4D dataset representation in Paraview.

        This class is the base app designed to enable an easy storage
        and access layer to the data, which is stored in the models
        module.
        """
        # Initialize the PV web protocols
        super().__init__()
        # Save the run directory
        self._run_dir = pathlib.Path(dirname)

        # disable automatic camera reset on 'Show'
        pvs._DisableFirstRenderCameraReset()
        pvs.GetRenderView().EnableRenderOnInteraction = 0

        # Get the initial 'Render View'
        self.view = pvs.GetActiveView()
        self.view.ViewSize = [600, 600]
        # The view height [pixels] that the text is sized for (see size_text)
        self._text_view_height = self.view.ViewSize[1]
        # The time stamp's display, once a run is loaded (see _setup_views)
        self._time_display = None
        # Keep the blue-grey background ParaView 5.10 drew by default. Newer
        # versions default to a warm grey palette, so set it explicitly.
        self.view.UseColorPaletteForBackground = 0
        self.view.Background = [0.32, 0.34, 0.43]
        self.view.AxesGrid = "GridAxes3DActor"
        self.view.CenterOfRotation = [0, 0, 0]
        self.view.StereoType = "Crystal Eyes"
        self.view.CameraPosition = [-3, 3, 3]
        self.view.CameraFocalPoint = [0, 0, 0]
        self.view.CameraViewUp = [0, 0, 1]
        self.view.CameraFocalDisk = 1.0
        self.view.CameraParallelScale = 2
        self.view.BackEnd = "OSPRay raycaster"
        self.view.OSPRayMaterialLibrary = pvs.GetMaterialLibrary()

        self.view.UseLight = 1
        custom_light = pvs.AddLight()
        custom_light.Coords = "Camera"
        custom_light.Intensity = 0.5
        custom_light.Type = "Positional"
        custom_light.Enable = 1

        # Track the current scalar bar and its visibility
        self._scalarbar_visible = False
        # The latest call of each kind that set up the view (the client's, and
        # the defaults this class applies itself), replayed when a run of the
        # other model type rebuilds the pipeline
        self._client_calls = {}
        # Whether the satellites and their fieldlines are shown, kept across
        # changes of run
        self._satellites_visible = INITIAL_VISIBILITY["satellites"]
        self._fieldlines_visible = INITIAL_VISIBILITY["sat_fieldlines"]
        self._current_lut = None

    @exportRpc("pv.h3lioviz.load_model")
    def load_model(self, run_id, program="enlil"):
        """
        Load a specific model run, identified by the *run_id*

        run_id : str
            identifier for the run to be loaded
        program : str
            Name of the program (enlil or euhforia)
        """
        if not isinstance(run_id, str) or not RUN_ID_PATTERN.fullmatch(run_id):
            raise ValueError(f"Invalid run id: {run_id!r}")
        run_dir_name = f"pv-ready-data-{run_id}"
        data_dir = self._run_dir / run_dir_name
        if not data_dir.exists():
            total_B, used_B, free_B = shutil.disk_usage(self._run_dir)
            free_GiB = free_B / 1024**3
            total_GiB = total_B / 1024**3
            if free_GiB < STORAGE_SPACE_CUTOFF_GIB:
                raise RuntimeError(
                    f"Less than {STORAGE_SPACE_CUTOFF_GIB}GiB of disk space for path {self._run_dir} so run cannot be downloaded. Currently there is {free_GiB:.1f}GiB of free space out of the total {total_GiB:.1f}GiB."
                )

            s3_bucket = os.environ.get("S3_BUCKET_NAME")
            if s3_bucket is not None:
                print("Run data does not exist locally, checking if data exists on S3")
                s3_source_dir = f"s3://{s3_bucket}/data/h3lioviz/{run_dir_name}"

                download_start = datetime.datetime.now()
                print(
                    f"Attempting to copy run from S3 to local storage. Started at {download_start}"
                )

                try:
                    subprocess.check_output(
                        ["s5cmd", "cp", f"{s3_source_dir}/*", data_dir]
                    ).decode("utf-8")
                except subprocess.CalledProcessError as e:
                    if (e.output is not None) and (
                        "no object found" in e.output.decode("utf-8")
                    ):
                        raise ValueError(f"No run available for id: {run_id}")
                    else:
                        print(e.output)
                        print(
                            f"An error occurred while downloading data for run {run_id} from S3. See above output for command output."
                        )
                        raise e

                download_complete = datetime.datetime.now()
                print(
                    f"Download complete at {download_complete}. Duration: {download_complete - download_start}"
                )
            else:
                raise ValueError(f"No run available for id: {run_id}")

        # Automatic detection of data source Enlil vs Euhforia
        if len(list(data_dir.glob("*.vts"))):
            # Euhforia data has vts files, so if we detect any in
            # this directory then that is the model we will use
            program = "euhforia"
        if program not in MODELS:
            raise ValueError(
                f"We cannot load {program} data at this time, only enlil and euhforia are supported"
            )
        model_class = MODELS[program]

        if not hasattr(self, "model"):
            # First load of this session: build the model and its pipeline
            self.model = model_class(data_dir)
            self._init_filters()
        elif type(self.model) is model_class:
            # A run of the same model type: switch the files under the
            # existing pipeline instead of recreating all the filters
            self.model.change_run(data_dir)
            # Update the satellite data files associated with the run
            self._setup_satellites()
            self._show_first_time_step()
            # Force an update and re-render
            self.model.data.UpdatePipeline()
            pvs.Render(self.view)
        else:
            # A run of the other model type (Enlil and Euhforia): its variable
            # names and pipeline differ, so build everything again. Build the
            # new model's reader first, so a run whose reader cannot be built
            # leaves the current one as it was. A failure after that leaves
            # this session unusable; the client has to start a new one.
            old_sources = list(pvs.GetSources().values())
            try:
                model = model_class(data_dir)
            except Exception:
                self._delete_sources(
                    s for s in pvs.GetSources().values() if s not in old_sources
                )
                raise
            client_calls = list(self._client_calls.values())
            self._delete_pipeline(old_sources)
            self.model = model
            self._init_filters()
            # The client does not send its settings again on a change of run
            self._replay(client_calls)

    def _init_filters(self):
        """Initialize all of the paraview filters"""
        # Force all cell data to point data in the volume
        if isinstance(self.model, models.Enlil):
            # Enlil's point data is joined across longitude 0/360 when its
            # grid passes the filter's check (see
            # longitude_wrapped_point_data.py), so the slices, contours, CME,
            # threshold and field lines built on it show no line at 0/360.
            # The slices cut this point data instead of converting their own
            # cell data, which also removes the lines where a tilted plane
            # crosses a boundary between latitude cells.
            self.data = pvs.LongitudeWrappedCellDataToPointData(
                registrationName="3D-CellDatatoPointData", Input=self.model.data
            )
            to_slice = self.data
            convert_on_slice = False
        else:
            # Euhforia uses ParaView's Cell Data to Point Data, in 3D and
            # again on each slice: the filter above has been tested only on
            # Enlil runs
            self.data = pvs.CellDatatoPointData(
                registrationName="3D-CellDatatoPointData", Input=self.model.data
            )
            self.data.ProcessAllArrays = 1
            self.data.PassCellData = 1
            to_slice = self.model.data
            convert_on_slice = True

        self.bvec = pvs.Calculator(registrationName="3D-Bvec", Input=self.data)
        self.bvec.AttributeType = "Point Data"
        self.bvec.ResultArrayName = "Bvec"
        self.bvec.Function = (
            f"{self.model.get_variable('bx')}*iHat"
            f" + {self.model.get_variable('by')}*jHat"
            f" + {self.model.get_variable('bz')}*kHat"
        )

        self.time_string = pvs.Text(registrationName="Time")
        # Don't add in any text right now
        self.time_string.Text = ""
        self._previous_time = None

        # Create a logo watermark that stays fixed in the view
        # The logo file should be placed in the assets directory
        self.logo = pvs.Logo(registrationName="InstituteLogo")
        logo_path = pathlib.Path("/pvw/server/assets/lasp-stacked.reverse.xsmall.png")
        if logo_path.exists():
            self.logo.Texture = pvs.CreateTexture(str(logo_path))

        # create a new 'Threshold' to represent the CME
        # self.threshold_cme = pvs.Threshold(registrationName="CME", Input=self.data)
        # self.threshold_cme.UpperThreshold = 0.001
        # self.threshold_cme.Scalars = ["POINTS", self.model.get_variable("dp")]
        # self.threshold_cme.ThresholdMethod = "Above Upper Threshold"
        # DP is the variable name in Enlil
        self.threshold_cme = pvs.Clip(registrationName="CME", Input=self.data)
        self.threshold_cme.ClipType = "Scalar"
        # 0 == above the value, 1 == below
        self.threshold_cme.Invert = 0
        self.threshold_cme.Scalars = ["POINTS", self.model.get_variable("dp")]
        self.threshold_cme.Value = 0.001

        self.cme = pvs.Contour(registrationName="contoured_cme", Input=self.data)
        self.cme.ContourBy = ["POINTS", self.model.get_variable("dp")]
        self.cme.ComputeNormals = 0
        self.cme.Isosurfaces = [0.01]
        self.cme.PointMergeMethod = "Uniform Binning"

        self.cme_contours = pvs.Contour(
            registrationName="CME-contour", Input=self.threshold_cme
        )
        self.cme_contours.ContourBy = ["POINTS", self.model.get_variable("density")]
        self.cme_contours.Isosurfaces = []
        self.cme_contours.PointMergeMethod = "Uniform Binning"

        # Create a threshold that can be modified by the user, we use
        # two contours here instead because it looks a bit nicer.
        self.threshold = pvs.Contour(registrationName="Threshold", Input=self.data)
        self.threshold.ContourBy = ["POINTS", self.model.get_variable("density")]
        self.threshold.Isosurfaces = [10, 50]
        self.threshold.PointMergeMethod = "Uniform Binning"

        # Create the slices
        self.lon_slice = slice.Slice(
            to_slice,
            convert_on_slice,
            slice_type="Plane",
            normal=(0, 0, 1),
            name="Longitude",
        )
        self.lat_slice = slice.Slice(
            to_slice,
            convert_on_slice,
            slice_type="Plane",
            normal=(0, 1, 0),
            name="Latitude",
        )
        self.radial_slice = slice.Slice(
            to_slice, convert_on_slice, slice_type="Sphere", radius=1, name="Radial"
        )

        # Dictionary mapping of string names to the object
        self.objs = {
            s: getattr(self, s)
            for s in (
                "cme",
                "data",
                "threshold",
                "cme_contours",
            )
        }
        self._setup_views()
        # After we have a view, we can start adding the satellites
        self._setup_satellites()
        self.update(None, None)

        # Call the update function every time the TimeKeeper gets modified
        # The final 1.0 is optional, but sets it as high priority to first
        # do this before other rendering.
        self._time_observer = pvs.GetAnimationScene().TimeKeeper.AddObserver(
            "PropertyModifiedEvent", self.update, 1.0
        )
        self._show_first_time_step()

        # Set the default to have the slice go through Earth
        self.snap_solar_plane("ecliptic")

    def _show_first_time_step(self):
        """
        Move the view to the first time step of the loaded run.

        Until the client picks a time, the view would otherwise stay at time
        0, labelled 1970-01-01, or after a change of run at the previous
        run's time, which is outside this run, so none of its data is drawn.
        """
        scene = pvs.GetAnimationScene()
        scene.UpdateAnimationUsingDataTimeSteps()
        times = list(scene.TimeKeeper.TimestepValues)
        if times:
            scene.AnimationTime = times[0]
        # Position everything for this time, even if the time is unchanged:
        # the satellites may have a new run's position data
        self._previous_time = None
        self.update(None, None)

    def _delete_pipeline(self, sources):
        """
        Delete the pipeline objects of the current model, including its
        readers, so a model of another type can be built in their place.

        Parameters
        ----------
        sources : list
            Every pipeline object of the current model
        """
        pvs.GetAnimationScene().TimeKeeper.RemoveObserver(self._time_observer)
        # The time stamp's display is deleted with the pipeline
        self._time_display = None
        # Hide the current scalar bar: color maps are not pipeline objects and
        # outlive it, so a bar for a variable the new model lacks would stay
        if self._current_lut is not None:
            pvs.GetScalarBar(self._current_lut, self.view).Visibility = 0
            self._current_lut = None
        # Textures are not pipeline sources, so note them before deleting the
        # sources that use them
        textures = [self.earth.texture, self.logo.Texture]
        self._delete_sources(sources)
        for texture in textures:
            if texture is not None:
                self._delete_texture(texture)
        # The streamlines' own color maps (GetColorTransferFunction with
        # separate=True); their displays are gone with the sources
        pxm = servermanager.ProxyManager()
        groups = ("lookup_tables", "piecewise_functions", "transfer_2d_functions")
        for group in groups:
            for (name, _), proxy in list(pxm.GetProxiesInGroup(group).items()):
                if name.startswith("Separate_"):
                    pxm.UnRegisterProxy(group, name, proxy)
        # _init_filters and _setup_satellites build these again
        for name in ("model", "sun", "earth", "satellites"):
            delattr(self, name)

    @staticmethod
    def _delete_texture(texture):
        """Delete a texture made by pvs.CreateTexture. pvs.Delete leaves a
        texture registered, and so alive, in the "textures" group that
        CreateTexture registered it in, so unregister it from there."""
        pxm = servermanager.ProxyManager()
        name = pxm.SMProxyManager.GetProxyName("textures", texture.SMProxy)
        if name:
            pxm.UnRegisterProxy("textures", name, texture)

    @staticmethod
    def _delete_sources(sources):
        """Delete pipeline objects, newest first, so no object is deleted
        while one built on it remains"""
        for source in sorted(
            sources, key=lambda s: int(s.GetGlobalIDAsString()), reverse=True
        ):
            pvs.Delete(source)

    def _remember(self, key, method, *args):
        """Keep the client's latest call of each kind (key), in call order"""
        self._client_calls.pop(key, None)
        self._client_calls[key] = (method, args)

    def _replay(self, calls):
        """Repeat the remembered calls on the rebuilt pipeline, in the order
        they were made; a call that fails is reported and skipped"""
        for method, args in calls:
            try:
                getattr(self, method)(*args)
            except Exception as e:
                print(f"Could not restore {method}{args} after a change of model: {e}")

    def _setup_views(self):
        """Setup the rendering view."""

        # Time string
        disp = pvs.Show(self.time_string, self.view, "TextSourceRepresentation")
        disp.WindowLocation = "Any Location"
        disp.Position = TIME_TEXT_POSITION
        disp.FontSize = self._font_size(TIME_TEXT_SIZE)
        self._time_display = disp
        self._raise_orientation_axes()

        # Logo watermark - fixed position in the corner
        def setup_logo(disp):
            disp.Interactivity = 0
            disp.Position = [0.95, 0.02]

        self.logo_display = LazyDisplay(
            self.logo, self.view, "LogoSourceRepresentation", setup=setup_logo
        )

        # get color transfer function/color map for Bz initially
        bzLUT = pvs.GetColorTransferFunction(self.model.get_variable("bz"))
        bzLUT.RGBPoints = [
            -10,
            0.231373,
            0.298039,
            0.752941,
            0,
            0.865003,
            0.865003,
            0.865003,
            10,
            0.705882,
            0.0156863,
            0.14902,
        ]
        bzLUT.ScalarRangeInitialized = 1.0
        # get opacity transfer function/opacity map for 'Bz'
        bzPWF = pvs.GetOpacityTransferFunction(self.model.get_variable("bz"))
        bzPWF.Points = [-10, 0.0, 0.5, 0.0, 10, 1.0, 0.5, 0.0]
        bzPWF.ScalarRangeInitialized = 1

        # The variable the colored surfaces are colored by
        self._color_variable = self.model.get_variable("bz")

        # CME Threshold
        def setup_cme(disp):
            disp.Representation = "Surface"
            disp.ColorArrayName = [None, ""]
            disp.Opacity = 0.25

        # CME Contours and the threshold
        def setup_colored(disp):
            disp.Representation = "Surface"
            disp.ColorArrayName = ["POINTS", self.model.get_variable("bz")]
            disp.LookupTable = bzLUT
            if self._color_variable != self.model.get_variable("bz"):
                # The coloring a display shown from the start would have now
                color_by(disp, self._color_variable)

        # The displays are created when first shown
        self.displays = {
            "cme": LazyDisplay(self.cme, self.view, setup=setup_cme),
            "cme_contours": LazyDisplay(
                self.cme_contours, self.view, setup=setup_colored
            ),
            "threshold": LazyDisplay(self.threshold, self.view, setup=setup_colored),
        }

        # Set colormaps
        for name in DEFAULT_CMAP:
            self.set_colormap(name)

        # Store the initial LUT and hide scalar bar by default
        self._current_lut = bzLUT
        cbar = pvs.GetScalarBar(bzLUT, self.view)
        cbar.Visibility = 0

        # Show what is visible initially, so only those displays get created.
        # Not the satellites or their fieldlines: they do not exist yet here
        # ("sat_fieldlines" loops over self.satellites, and the satellites are
        # shown by toggle_satellites, not change_visibility), and
        # _setup_satellites shows them when they are on.
        for obj, visible in INITIAL_VISIBILITY.items():
            if visible and obj not in ("satellites", "sat_fieldlines"):
                self.change_visibility(obj, "on")

        # restore active source
        pvs.SetActiveSource(None)

    def _font_size(self, fraction: float) -> int:
        """Return a text size [pixels] that is the given fraction of the
        height of the view the text is sized for."""
        return max(1, round(fraction * self._text_view_height))

    def _size_colorbar(self, cbar: servermanager.Proxy) -> None:
        """Set the size of a color bar's text and its thickness for the
        height of the view. cbar is a ParaView scalar bar proxy."""
        size = self._font_size(COLORBAR_SIZE)
        cbar.TitleFontSize = size
        cbar.LabelFontSize = size
        cbar.ScalarBarThickness = size

    def size_text(self, view_height: int) -> None:
        """Size the time stamp, the color bar and the satellites' labels for
        a view of the given height [pixels]. app_server.py calls it before
        each image is rendered, because the client can ask for an image of
        any size."""
        if view_height == self._text_view_height:
            return
        self._text_view_height = view_height
        # Images are also asked for before a run is loaded, when there is no
        # time stamp, color bar or satellite yet. Each gets its size when it
        # is set up (_setup_views, change_color_variable, _setup_satellites).
        if self._time_display is not None:
            self._time_display.FontSize = self._font_size(TIME_TEXT_SIZE)
        if self._current_lut is not None:
            self._size_colorbar(pvs.GetScalarBar(self._current_lut, self.view))
        if hasattr(self, "satellites"):
            label_size = self._font_size(SATELLITE_LABEL_SIZE)
            # The Earth's label is never shown, so only the satellites'
            for sat in self.satellites.values():
                sat.set_label_size(label_size)

    def _raise_orientation_axes(self) -> None:
        """
        Move the orientation axes (the small X, Y and Z arrows) up from the
        bottom left corner, so that they are not drawn over the time stamp.
        Called when the view is set up.
        """
        # The view's own render window (the session runs in this process)
        window = self.view.SMProxy.GetClientSideObject().GetRenderWindow()
        renderers = window.GetRenderers()
        raised = 0
        for i in range(renderers.GetNumberOfItems()):
            renderer = renderers.GetItemAsObject(i)
            left, bottom, right, top = renderer.GetViewport()
            # ParaView gives the axes' renderer no name. It is the one in
            # layer 1 that starts at the view's left edge and covers only
            # part of the view.
            if renderer.GetLayer() == 1 and left == 0 and right < 1:
                height = top - bottom
                renderer.SetViewport(left, AXES_BOTTOM, right, AXES_BOTTOM + height)
                raised += 1
        if raised != 1:
            # Another ParaView version may lay its renderers out differently
            print(f"Expected to raise 1 orientation axes renderer, raised {raised}")

    def _setup_satellites(self):
        """
        Initializes the satellite locations and objects.

        On a change of run, the Sun, the Earth and the satellites both runs
        have are kept and given the new run's position data; satellites
        only the old run has are deleted, and those only the new run has are
        created. Satellites and fieldlines keep the visibility the user chose.
        The caller moves them to the new run's time.
        """
        if not hasattr(self, "sun"):
            self.sun = satellite.Sun(view=self.view)
            self.earth = satellite.Earth(self.model.satellites["earth"], view=self.view)
            self.earth.add_fieldline(self.bvec)
            self.earth.show()
            if self._fieldlines_visible:
                self.earth.show_fieldline()
            self.satellites = {}
        else:
            self.earth.change_satellite_data(self.model.satellites["earth"])

        # TODO: Use the other satellites eventually
        # For now, we are only showing the stereo spacecraft
        wanted = {
            x.name: x for x in self.model.satellites.values() if "stereo" in x.name
        }
        for name in list(self.satellites):
            if name not in wanted:
                self.satellites.pop(name).delete()
        for name, model_satellite in wanted.items():
            if name in self.satellites:
                self.satellites[name].change_satellite_data(model_satellite)
                continue
            sat = satellite.Satellite(model_satellite, view=self.view)
            sat.set_label_size(self._font_size(SATELLITE_LABEL_SIZE))
            # Add the fieldline to the satellite
            sat.add_fieldline(self.bvec)
            if self._satellites_visible:
                sat.show()
            if self._fieldlines_visible:
                sat.show_fieldline()
            self.satellites[name] = sat

    @exportRpc("pv.h3lioviz.get_available_runs")
    def get_available_runs(self):
        """
        Get a list of available runs to choose from.

        Returns
        -------
        List of available runs and metadata
        """
        # Each run will have a metadata.json associated with it
        # in the directory for the run.
        #   /data/run1/pv-data-3d.nc
        #   /data/run1/metadata.json
        #   /data/run2/pv-data-3d.nc
        runs = []
        # Get all folders in this directory
        for path in self._run_dir.glob("**/"):
            # If there is a metadata item in the
            # directory, append that to our run list
            run_info = path / "metadata.json"
            if run_info.exists():
                with open(run_info, "r") as f:
                    runs.append(json.loads(f.read()))

        return runs

    @exportRpc("pv.h3lioviz.get_variable_range")
    def get_variable_range(self, name):
        """
        Get the range of values for a variable at the current timestep.

        name : str
            Name of variable to colormap all of the surfaces by
        """
        variable = self.model.get_variable(name)
        return self.model.data.CellData.GetArray(variable).GetRange()

    @exportRpc("pv.h3lioviz.visibility")
    def change_visibility(self, obj, visibility):
        """
        Change the visibility of an object.

        obj : str
            Name of the object to update
        visibility : str ("on", "off")
            What to set the visibility to for the given object
        """
        self._remember(("visibility", obj), "change_visibility", obj, visibility)
        if visibility == "on":
            if obj == "lon_slice":
                self.lon_slice.show()
            elif obj == "lat_slice":
                self.lat_slice.show()
            elif obj == "radial_slice":
                self.radial_slice.show()
            elif obj == "lon_streamlines":
                self.lon_slice.show_streamlines()
            elif obj == "lat_streamlines":
                self.lat_slice.show_streamlines()
            elif obj == "sat_fieldlines":
                self._fieldlines_visible = True
                for sat in self.satellites:
                    self.satellites[sat].show_fieldline()
                self.earth.show_fieldline()
            elif obj == "logo":
                self.logo_display.show()
            elif obj == "color_bar":
                self.set_scalarbar_visibility(True)
            elif obj in self.displays:
                self.displays[obj].show()
            else:
                pvs.Show(self.objs[obj], self.view)

        elif visibility == "off":
            if obj == "lon_slice":
                self.lon_slice.hide()
            elif obj == "lat_slice":
                self.lat_slice.hide()
            elif obj == "radial_slice":
                self.radial_slice.hide()
            elif obj == "lon_streamlines":
                self.lon_slice.hide_streamlines()
            elif obj == "lat_streamlines":
                self.lat_slice.hide_streamlines()
            elif obj == "sat_fieldlines":
                self._fieldlines_visible = False
                for sat in self.satellites:
                    self.satellites[sat].hide_fieldline()
                self.earth.hide_fieldline()
            elif obj == "logo":
                self.logo_display.hide()
            elif obj == "color_bar":
                self.set_scalarbar_visibility(False)
            elif obj in self.displays:
                self.displays[obj].hide()
            else:
                pvs.Hide(self.objs[obj], self.view)
        else:
            return ["Visibility can only be 'on' or 'off'"]

    @exportRpc("pv.h3lioviz.colorby")
    def change_color_variable(self, name):
        """
        Change the visibility of an object.

        name : str
            Name of variable to colormap all of the surfaces by
        """
        self._remember("colorby", "change_color_variable", name)
        # Use a dictionary to map the variable received to the internal name
        variable = self.model.get_variable(name)
        label = VARIABLE_LABEL[name]

        # Color the displays created on demand that show this variable (those
        # not created yet get it when they are created); the slices get it
        # below.
        self._color_variable = variable
        for obj in ("cme_contours", "threshold"):
            if self.displays[obj].created:
                pvs.ColorBy(self.displays[obj].display, variable)

        # Also update the colorbar orientation information. It belongs to the
        # variable's color map, so it is set whether or not those displays exist.
        cbar = pvs.GetScalarBar(pvs.GetColorTransferFunction(variable), self.view)
        cbar.AutoOrient = 0
        cbar.Orientation = "Vertical"
        # Position (the bar's lower left corner) and ScalarBarLength are
        # fractions of the view's size, so the bar stays centered along the
        # right side when the view is resized. ParaView uses Position only
        # when WindowLocation is "Any Location"; its other values pin the bar
        # to a corner of the view or to the middle of its top or bottom edge.
        cbar.WindowLocation = "Any Location"
        cbar.ScalarBarLength = COLORBAR_LENGTH
        cbar.Position = [COLORBAR_LEFT, (1 - COLORBAR_LENGTH) / 2]
        self._size_colorbar(cbar)
        cbar.TextPosition = "Ticks left/bottom, annotations right/top"
        cbar.Title = label
        cbar.ComponentTitle = ""
        # Disables the endpoints which can be formatted differently
        cbar.AddRangeLabels = 0

        self.lon_slice.variable = variable
        self.lat_slice.variable = variable
        self.radial_slice.variable = variable
        self.update_opacity(name)
        self.update_lut(name)

        # Update the current LUT reference and apply visibility state
        lut = pvs.GetColorTransferFunction(variable)
        # Hide the old scalar bar if it was a different variable
        if self._current_lut is not None and self._current_lut != lut:
            old_cbar = pvs.GetScalarBar(self._current_lut, self.view)
            old_cbar.Visibility = 0
        self._current_lut = lut
        # Apply the current visibility preference to the new scalar bar
        self._update_scalarbar()

        # restore active source
        pvs.SetActiveSource(None)
        # No render here: a render in an RPC sends no image to the client,
        # which asks for one itself (viewport.image.push) after the change

    def set_scalarbar_visibility(self, visible):
        """
        Set the visibility of the scalar bar.

        visible : bool
            Whether the scalar bar should be visible
        """
        self._scalarbar_visible = visible
        self._update_scalarbar()

    def _update_scalarbar(self):
        """
        Update the scalar bar visibility based on current state.

        Shows or hides the single scalar bar for the current color variable.
        """
        if self._current_lut is None:
            return

        cbar = pvs.GetScalarBar(self._current_lut, self.view)
        cbar.Visibility = 1 if self._scalarbar_visible else 0

    def update_lut(self, name):
        """
        Set the variable range of the lookup table.

        name : str
            Name of variable to update
        """
        variable = self.model.get_variable(name)
        lut = pvs.GetColorTransferFunction(variable)
        lut.RescaleTransferFunction(LUT_RANGE[name])
        lut.AutomaticRescaleRangeMode = "Never"

    def update_opacity(self, name):
        """
        Set the variable range of the opacity lookup table.

        name : str
            Name of variable to update
        """
        variable = self.model.get_variable(name)
        opacity_map = pvs.GetOpacityTransferFunction(variable)
        # Create the control points
        points = OPACITY_VALUES[name]
        data_range = LUT_RANGE[name]
        # opacity_map.Points order of flattened list is
        # (data-value, opacity, mid-point, sharpness)
        if len(points) == 2:
            # only min/max values to map
            opacity_map.Points = [
                data_range[0],
                points[0],
                0.5,
                0,
                data_range[1],
                points[1],
                0.5,
                0,
            ]
        elif len(points) == 3:
            # min/mid/max
            opacity_map.Points = [
                data_range[0],
                points[0],
                0.5,
                0,
                (data_range[0] + data_range[1]) / 2,
                points[1],
                0.5,
                0,
                data_range[1],
                points[2],
                0.5,
                0,
            ]
        else:
            raise ValueError("Opacity needs 2 or 3 points to map")

    @exportRpc("pv.h3lioviz.set_colormap")
    def set_colormap(self, name, cmap_name=None):
        """
        Set the colormap for the variable.

        name : str
            Name of the variable to set the colormap of
        cmap_name : str
            Name of the colormap to apply
        """
        self._remember(("colormap", name), "set_colormap", name, cmap_name)
        # Use a dictionary to map the variable received to the internal name
        variable = self.model.get_variable(name)
        lut = pvs.GetColorTransferFunction(variable)
        # If cmap_name is None, use the default version
        preset = cmap_name or DEFAULT_CMAP[name]
        lut.ApplyPreset(PRESET_RENAMES.get(preset, preset))
        lut.EnableOpacityMapping = 1

    @exportRpc("pv.h3lioviz.set_range")
    def set_range(self, name, range):
        """
        Set the range of values used for colormapping.

        name : str
            Name of the variable to set the colormap of
        range : list[2]
            A list of the minimum and maximum values to colormap over
        """
        if (
            not isinstance(range, (list, tuple))
            or len(range) != 2
            or not all(_finite_number(v) for v in range)
            or range[0] > range[1]
        ):
            # Checked before it is stored, as in set_opacity
            raise ValueError("A range needs a finite minimum and maximum, in order")
        self._remember(("range", name), "set_range", name, range)
        LUT_RANGE[name] = range
        self.update_lut(name)
        # The opacity points are placed over the variable's range, so follow
        # it, as a replay after a change of model does
        self.update_opacity(name)

    @exportRpc("pv.h3lioviz.set_opacity")
    def set_opacity(self, name, range):
        """
        Set the range of values used for opacity-mapping.

        Opacity values are between 0 and 1, and will be applied
        to the current data range of the variables.

        name : str
            Name of the variable to set the opacity of
        range : list[2 or 3]
            A list of the minimum and maximum opacity values if 2 elements
            are given, or the minimum, midpoint, and maximum if 3 elements
            are given.
        """
        if (
            not isinstance(range, (list, tuple))
            or len(range) not in (2, 3)
            or not all(_finite_number(v) for v in range)
        ):
            # Checked before it is stored, so a bad call cannot leave a value
            # that every later color change of this variable would trip over
            raise ValueError("Opacity needs 2 or 3 finite points to map")
        self._remember(("opacity", name), "set_opacity", name, range)
        OPACITY_VALUES[name] = range
        self.update_opacity(name)

    @exportRpc("pv.h3lioviz.set_threshold")
    def set_threshold(self, name, range):
        """
        Set the variable and range of values to be used for the threshold.

        name : str
            Name of the variable to use for the thresholding
        range : list[2]
            A list of the minimum and maximum values to threshold by
        """
        self._remember("threshold", "set_threshold", name, range)
        variable = self.model.get_variable(name)
        # The quantity of interest
        self.threshold.ContourBy = ["POINTS", variable]
        self.threshold.Isosurfaces = range

    @exportRpc("pv.h3lioviz.set_contours")
    def set_contours(self, name, values):
        """
        Set the variable and a list of values to be used for the contours.

        name : str
            Name of the variable to use for the contouring
        values : list
            A list of the values to contour by
        """
        self._remember("contours", "set_contours", name, values)
        variable = self.model.get_variable(name)
        # The quantity of interest
        self.cme_contours.ContourBy = ["POINTS", variable]
        self.cme_contours.Isosurfaces = values

    @exportRpc("pv.h3lioviz.snap_solar_plane")
    def snap_solar_plane(self, clip):
        """Snap the solar plane to either the solar equator or Sun-Earth plane.

        clip : str
            Name of the plane to snap to. Either "ecliptic" (Earth) or
            "equator" (heliographic equator).
        """
        if clip not in ("ecliptic", "equator"):
            # Checked before it is remembered, so a bad call does not replace
            # the plane a change of model replays
            raise ValueError(
                'The snapping clip plane must be either "ecliptic" or "equator"'
            )
        # Same key as rotate_plane("lon", ...): both set the longitude plane,
        # so only the later of the two is replayed
        self._remember("lon_plane", "snap_solar_plane", clip)
        if clip == "ecliptic":
            if not hasattr(self, "earth"):
                # We don't have earth's location, so just return
                return
            # We have to have an Earth location for this to work
            # (-z, 0, x), y is frozen, so tilt is only in the xz plane
            # -z rotates by 90 degrees to get the normal vector to the plane
            # that contains Earth
            loc = [-self.earth.sat.Center[2], 0, self.earth.sat.Center[0]]
        else:
            # The equator: standard coordinates, so the plane is purely in xy
            # and z is perpendicular
            loc = [0, 0, 1]

        self.lon_slice.slice_data.SliceType.Normal = loc
        # Also update the stream source so they stay in-sync
        self.lon_slice.stream_source.Normal = loc

    @exportRpc("pv.h3lioviz.rotate_plane")
    def rotate_plane(self, plane, angle):
        """
        Rotate the desired plane to the given angle.

        plane : str
            Plane to rotate (lon, lat).
        angle : float
            Angle (in degrees) for the tilt of the ecliptic/solar plane.
        """
        if plane not in ("lon", "lat") or not _finite_number(angle):
            # Checked before it is remembered, as in snap_solar_plane
            raise ValueError(
                "You can only rotate the 'lon' or 'lat' plane, by a number"
            )
        self._remember(f"{plane}_plane", "rotate_plane", plane, angle)
        angle_rad = math.radians(angle)
        x = math.cos(angle_rad)
        y = math.sin(angle_rad)
        if plane == "lon":
            # We want the normal to the plane, so we are really rotating the
            # normal vector here, which swaps the x/z and adds a negative
            # tilt is only in the xz plane
            loc = [-y, 0, -x]
            self.lon_slice.slice_data.SliceType.Normal = loc
            self.lon_slice.stream_source.Normal = loc
        elif plane == "lat":
            loc = [-y, x, 0]
            self.lat_slice.slice_data.SliceType.Normal = loc
            self.lat_slice.stream_source.Normal = loc

    @exportRpc("pv.h3lioviz.snap_to_view")
    def snap_to_view(self, plane):
        """Snap to the given planar view

        plane : str
            Plane to snap to (ecliptic, meridional, initial)
        """
        if plane == "ecliptic":
            # Go up in Z
            self.view.CameraPosition = [0, 0, 7.5]
            # Point Earth to the right (Y down)
            self.view.CameraViewUp = [0, -1, 0]
        elif plane == "meridional":
            # Go out in Y
            self.view.CameraPosition = [0, 7.5, 0]
            # Point Earth to the right (Z up)
            self.view.CameraViewUp = [0, 0, 1]
        elif plane == "initial":
            # Reset to the initial values
            self.view.CameraPosition = [-3, 3, 3]
            self.view.CameraViewUp = [0, 0, 1]
        else:
            raise ValueError(
                'Invalid string, only "ecliptic", "meridional", '
                'and "initial" are allowed.'
            )
        # Force the focal point to be the sun
        self.view.CameraFocalPoint = [0, 0, 0]

    @exportRpc("pv.h3lioviz.toggle_satellites")
    def toggle_satellites(self, visibility):
        """
        Toggles the visibility of the satellites on/off from the view

        visibility : str ("on", "off")
            What to set the visibility to
        """
        self._remember("satellites", "toggle_satellites", visibility)
        if visibility == "on":
            hide_show = "show"
        elif visibility == "off":
            hide_show = "hide"
        else:
            return ["Visibility can only be 'on' or 'off'"]
        self._satellites_visible = visibility == "on"
        for sat in self.satellites:
            # Call the hide() or show() method
            getattr(self.satellites[sat], hide_show)()

    @exportRpc("pv.h3lioviz.get_satellite_times")
    def get_satellite_time(self, sat):
        """
        Returns a time-series of data for the given satellite and variable.

        sat : str
            Name of the satellite (earth, stereoa, stereob)
        variable : str
            Variable of interest

        Returns
        -------
        List of times from epoch
        """
        if sat == "earth":
            return self.earth.get_times()
        return self.satellites[sat].get_times()

    @exportRpc("pv.h3lioviz.get_satellite_data")
    def get_satellite_data(self, sat):
        """
        Returns a time-series of data for the given satellite and variable.

        sat : str
            Name of the satellite (earth, stereoa, stereob)

        Returns
        -------
        JSON formatted similarly to a LaTiS-response
        """
        if sat == "earth":
            return self.earth.evolution.as_latis()
        return self.satellites[sat].evolution.as_latis()

    def update(self, caller, event):
        """
        Update function to call every time the time variable has changed.
        """
        curr_time = self.get_current_time()
        if self._previous_time == curr_time:
            # This is the same timestep, so we don't need to
            # update anything now
            return
        # SWPC's product standards ask for the time in this form, with the
        # step's own minutes and a Z because the time is UTC.
        self.time_string.Text = curr_time.strftime("%Y-%m-%d %H:%MZ")

        for x in self.satellites:
            # Update the satellite positions based on the evolution data
            self.satellites[x].update(curr_time)

        # Rotate the Earth image
        self.earth.update(curr_time)
        self._previous_time = curr_time

    def get_current_time(self):
        """Retrieves the current time of the view.

        Returns
        -------
        datetime of the current timestep
        """
        pv_time = pvs.GetAnimationScene().TimeKeeper.Time
        # The internal time variable on the ViewTime attribute is stored as
        # seconds from 1970-01-01, so we use that epoch directly internally.
        return datetime.datetime(1970, 1, 1) + datetime.timedelta(seconds=pv_time)
