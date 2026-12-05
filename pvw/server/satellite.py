import pathlib

import paraview.simple as pvs

from display import LazyDisplay

# List of satellite colors
SATELLITE_COLORS = {
    "mars": [1.0, 0.0, 0.0],
    "venus": [0.5, 0.5, 0.0],
    "mercury": [0.1, 0.1, 0.1],
    "earth": [0.0, 0.3333333333333333, 0.0],
    "stereoa": [177 / 255, 138 / 255, 142 / 255],
    "stereob": [94 / 255, 96 / 255, 185 / 255],
}

# Keep track of the name mapping that we want to show to users
SATELLITE_NAMES = {
    "earth": "Earth",
    "stereoa": "STEREO-A",
    "stereob": "STEREO-B",
    "venus": "Venus",
    "mars": "Mars",
    "mercury": "Mercury",
}

EARTH_SIZE = 0.025


class Satellite:
    """
    A satellite or observation point in space.

    Parameters
    ----------
    name : str
        Name of the satellite
    model_satellite : ModelSatellite
        Position data of the satellite
    representation : str
        What type of object to display the satellite as, one of
        ("box", "sphere")
    size : Number
        Edge-length of the box, or radius of the sphere
    center : 3-tuple
        (x, y, z) position of the satellite
    view : paraview.Simple.View
        A view to render the satellite into
    """

    def __init__(self, model_satellite, representation="box", size=0.02, view=None):
        self.size = size
        self.view = view
        if representation == "box":
            self.sat = pvs.Box()
            self.sat.XLength = size
            self.sat.YLength = size
            self.sat.ZLength = size
        elif representation == "sphere":
            self.sat = pvs.Sphere()
            self.sat.Radius = size
        else:
            raise ValueError("Satellite representation can only be 'box' or 'sphere'")

        self.model_satellite = model_satellite
        name = self.model_satellite.name
        self.color = (
            SATELLITE_COLORS[name] if name in SATELLITE_COLORS else [0.5, 0.5, 0.5]
        )
        self.label = pvs.Text()
        self.label.Text = SATELLITE_NAMES[name] if name in SATELLITE_NAMES else name
        # The label's text size [pixels] (see set_label_size)
        self.label_size = 14
        # The displays are created when the satellite is first shown
        self.sat_display = LazyDisplay(
            self.sat, self.view, setup=self._setup_sat_display
        )
        self.label_display = LazyDisplay(
            self.label,
            self.view,
            "TextSourceRepresentation",
            setup=self._setup_label_display,
        )
        self.fieldline_display = None

    def _setup_sat_display(self, disp):
        disp.Representation = "Surface"
        disp.AmbientColor = self.color
        disp.ColorArrayName = [None, ""]
        disp.DiffuseColor = self.color

    def _setup_label_display(self, disp):
        disp.TextPropMode = "Billboard 3D Text"
        disp.FontSize = self.label_size
        disp.WindowLocation = "Any Location"
        # Offset the center by the width to give some separation
        disp.BillboardPosition = [x + self.size for x in self.sat.Center]
        disp.Color = [0, 0, 0]  # Black text

    def set_label_size(self, size: int) -> None:
        """Set the label's text size [pixels]. The app calls it when it
        creates the satellite and when the height of the image changes, so
        that the label keeps its share of the image."""
        self.label_size = size
        # A label that has not been shown yet gets the size when it is created
        if self.label_display.created:
            self.label_display.display.FontSize = size

    def change_satellite_data(self, model_satellite):
        """Change the underlying satellite data file

        Parameters
        ----------

        model_satellite : ModelSatellite
            Position information for the satellite
        """
        self.model_satellite = model_satellite

    def add_fieldline(self, data):
        """
        Add a fieldline trace to this satellite.

        The seed point is at the satellite location and the tube
        uses the same color as the satellite.

        Parameters
        ----------
        data : Paraview point dataset
            3D Point dataset used for fieldline integration
        """
        stream_input = pvs.StreamTracer(
            registrationName=f"{self.model_satellite.name}-StreamTracer",
            Input=data,
            SeedType="Point Cloud",
        )
        stream_input.Vectors = ["POINTS", "Bvec"]
        # One point, at the satellite's center
        stream_input.SeedType.NumberOfPoints = 1
        stream_input.SeedType.Center = self.sat.Center
        stream_input.SeedType.Radius = 0.0
        stream_input.MaximumStreamlineLength = 3.4
        stream_input.ComputeVorticity = 0

        streamlines = pvs.Tube(
            registrationName=f"{self.model_satellite.name}-Streamlines",
            Input=stream_input,
        )
        streamlines.Capping = 1
        streamlines.Radius = 0.0025

        # Store the objects we need for later as attributes on self
        self.stream_input = stream_input
        self.streamlines = streamlines

        # Streamlines, created when first shown
        self.fieldline_display = LazyDisplay(
            self.streamlines, self.view, setup=self._setup_fieldline_display
        )

    def _setup_fieldline_display(self, disp):
        disp.Representation = "Surface"
        disp.ColorArrayName = [None, ""]
        disp.AmbientColor = self.color
        disp.DiffuseColor = self.color
        # Shade the tube as it has always been shaded: the display used to be
        # created right after the tube, while its seed was still at the origin
        # and the tube empty, so ParaView picked no normals array for it
        disp.SelectNormalArray = "None"

    def delete(self):
        """Delete this satellite's pipeline objects and their displays"""
        # Newest first, so nothing is deleted while a filter on it remains
        for source in (self.streamlines, self.stream_input, self.label, self.sat):
            pvs.Delete(source)

    def show(self):
        """Make the satellite visible"""
        self.sat_display.show()
        self.label_display.show()

    def hide(self):
        """Hide the satellite"""
        self.sat_display.hide()
        self.label_display.hide()

    def show_fieldline(self):
        self.fieldline_display.show()

    def hide_fieldline(self):
        self.fieldline_display.hide()

    def update(self, time):
        """
        Update the satellite position to this time

        Parameters
        ----------
        time : datetime
            The time of the visualization
        """
        self.sat.Center = self.model_satellite.get_position(time=time)
        if self.label_display.created:
            self.label_display.display.BillboardPosition = [
                x + self.size for x in self.sat.Center
            ]
        if hasattr(self, "stream_input"):
            self.stream_input.SeedType.Center = self.sat.Center


class Sun:
    """
    Representation of the sun

    Parameters
    ----------
    size : Number
        radius of the sun
    view : paraview.Simple.View
        A view to render the sun into
    """

    def __init__(self, size=0.075, view=None):
        self.size = size
        self.view = view

        # Sun representation
        self.sphere = pvs.Sphere()
        self.sphere.Center = [0.0, 0.0, 0.0]
        self.sphere.Radius = self.size
        self.sphere.ThetaResolution = 50
        self.sphere.PhiResolution = 50
        disp = pvs.Show(self.sphere, self.view, "GeometryRepresentation")

        # Yellow color
        self.color = [0.8313725490196079, 0.8313725490196079, 0.0]
        disp.Representation = "Surface"
        disp.AmbientColor = self.color
        disp.ColorArrayName = [None, ""]
        disp.DiffuseColor = self.color

    def hide(self):
        """Hide the sun"""
        pvs.Hide(self.sphere, self.view)


class Earth(Satellite):
    """
    Representation of the Earth

    Parameters
    ----------
    model_satellite : ModelSatellite
        Earth position in the model's coordinates
    size : Number
        radius of the Earth
    view : paraview.Simple.View
        A view to render the sun into
    """

    def __init__(self, model_satellite, size=0.025, view=None):
        super().__init__(model_satellite, representation="sphere", size=size, view=view)

        # Path to the Earth texture on our local system
        # cwd() is where paraview is launched from
        earth_path = pathlib.Path.cwd() / "pvw" / "server" / "assets"
        earth_path /= "land_shallow_topo_2048.jpg"
        # If we don't have the texture file, go download it.
        if not earth_path.exists():
            # Make the directories if they don't already exist
            earth_path.parent.mkdir(parents=True, exist_ok=True)
            import urllib.request

            url = (
                "https://eoimages.gsfc.nasa.gov/images/imagerecords/"
                "57000/57752/land_shallow_topo_2048.jpg"
            )
            # Make a request
            req = urllib.request.urlopen(url)
            # Write out the response to our local file
            with open(earth_path, "wb") as f:
                f.write(req.read())

        # We should have a local image file to use as a texture
        earth_image = pvs.CreateTexture(str(earth_path))
        self.texture = earth_image
        # Set up the sphere source
        sphere = self.sat
        sphere.ThetaResolution = 50
        # We need to perturb the StartTheta a small amount to not have a
        # seam/mismatch in the texture at 0
        sphere.StartTheta = 1e-3
        sphere.PhiResolution = 50
        # create a new 'Texture Map to Sphere'
        texture_map = pvs.TextureMaptoSphere(
            registrationName="EarthImage", Input=sphere
        )
        texture_map.PreventSeam = 0

        # Move the Earth sphere center back to zero for a translation
        # after rotation later.
        self.sat.Center = [0, 0, 0]

        # We want to rotate the Earth image with the hour of the day
        # To do that, we need to translate our object to the opposite
        # location of what it truly is, then rotate about the origin's
        # z-axis, then translate to the final location after the rotation.
        # TODO: This could be turned into a rotation matrix eventually to
        #       only calculate this at one step, rather than three successive
        #       filters being applied.
        t = pvs.Transform(registrationName="EarthTranslation1", Input=texture_map)
        t.Transform = "Transform"
        t.Transform.Translate = [0.0, 0.0, 0.0]
        self.translation1 = t
        t = pvs.Transform(registrationName="EarthRotation", Input=self.translation1)
        t.Transform = "Transform"
        t.Transform.Rotate = [0.0, 0.0, 0.0]
        self.rotation = t
        t = pvs.Transform(registrationName="EarthTranslation2", Input=self.rotation)
        t.Transform = "Transform"
        t.Transform.Translate = [0.0, 0.0, -1]
        self.translation2 = t

        # Show data from the image. The plain sphere and label are never
        # shown for the Earth, so their displays are never created.
        self.texture_display = LazyDisplay(
            self.translation2, self.view, setup=self._setup_texture_display
        )

    def _setup_texture_display(self, texture_map_disp):
        # trace defaults for the display properties.
        texture_map_disp.Representation = "Surface"
        texture_map_disp.ColorArrayName = [None, ""]
        texture_map_disp.SelectTCoordArray = "Texture Coordinates"
        texture_map_disp.SelectNormalArray = "Normals"
        texture_map_disp.SelectTangentArray = "None"
        texture_map_disp.Texture = self.texture
        # To get the proper orientation, flip the texture vertically. This
        # is what FlipTextures = 1 did before ParaView 5.13 removed it.
        texture_map_disp.TextureTransform.Scale = [1, -1, 1]

    def show(self):
        self.texture_display.show()

    def hide(self):
        self.texture_display.hide()

    def update(self, time):
        """
        Update the Earth image to this time

        Parameters
        ----------
        time : datetime
            The time of the visualization
        """
        # Update the position of the Earth first
        super().update(time)
        if not hasattr(self, "rotation"):
            # There is no earth image to rotate
            return
        # We want rotation to be from 0 -> 360
        rot = (time.hour + time.minute / 60) / 24 * 360
        # Rotate around Z with the hours of the day
        earth_pos = self.sat.Center
        # Move it negative first to apply the rotation
        self.translation1.Transform.Translate = [-x for x in earth_pos]
        self.rotation.Transform.Rotate = [0.0, 0.0, rot]
        # Then move it back positive to its actual location
        self.translation2.Transform.Translate = earth_pos


class _TexturedPlanet(Satellite):
    """Base for inner planets shown as textured spheres."""

    # Subclasses set these
    _radius_ratio = 1.0
    _texture_url = ""
    _registration_name = ""
    _asset_filename = ""

    def __init__(self, model_satellite, view):
        relative_size = self._radius_ratio * EARTH_SIZE
        super().__init__(
            model_satellite,
            representation="sphere",
            size=relative_size,
            view=view,
        )

        asset_path = pathlib.Path.cwd() / "pvw" / "server" / "assets" / self._asset_filename
        if not asset_path.exists():
            asset_path.parent.mkdir(parents=True, exist_ok=True)
            import urllib.request
            req = urllib.request.urlopen(self._texture_url)
            with open(asset_path, "wb") as f:
                f.write(req.read())

        self.texture = pvs.CreateTexture(str(asset_path))
        self.texture_map = pvs.TextureMaptoSphere(
            registrationName=self._registration_name, Input=self.sat,
        )
        self.texture_map.PreventSeam = 0
        self.texture_display = LazyDisplay(
            self.texture_map, self.view, setup=self._setup_texture_display,
        )

    def _setup_texture_display(self, disp):
        disp.Representation = "Surface"
        disp.ColorArrayName = [None, ""]
        disp.SelectTCoordArray = "Texture Coordinates"
        disp.SelectNormalArray = "Normals"
        disp.SelectTangentArray = "None"
        disp.Texture = self.texture
        disp.TextureTransform.Scale = [1, -1, 1]

    def show(self):
        self.texture_display.show()
        self.label_display.show()

    def hide(self):
        self.texture_display.hide()
        self.label_display.hide()


class Mars(_TexturedPlanet):
    _radius_ratio = 2106.1 / 3958.8
    _texture_url = (
        "https://assets.science.nasa.gov/content/dam/science/missions/hubble/"
        "releases/2007/12/STScI-01EVT6PMZQSAE9S5C3K9Z2TENG.tif/"
        "jcr:content/renditions/1800x824.jpg"
    )
    _registration_name = "MarsImage"
    _asset_filename = "mars.jpg"


class Venus(_TexturedPlanet):
    _radius_ratio = 3760.4 / 3958.8
    _texture_url = "https://space.jpl.nasa.gov/tmaps/pix/ven0aaa2.jpg"
    _registration_name = "VenusImage"
    _asset_filename = "venus.jpg"


class Mercury(_TexturedPlanet):
    _radius_ratio = 1516.0 / 3958.8
    _texture_url = (
        "https://svs.gsfc.nasa.gov/vis/a010000/a011100/a011197/"
        "Image1_1920x1080.jpg"
    )
    _registration_name = "MercuryImage"
    _asset_filename = "mercury.jpg"
