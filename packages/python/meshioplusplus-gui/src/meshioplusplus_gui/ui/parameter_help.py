"""Small, keyboard-accessible explanations at the point of entry."""

from html import escape

from PySide6.QtCore import QEvent, Qt
from PySide6.QtWidgets import (
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QToolButton,
    QWhatsThis,
    QWidget,
)

from .appearance import themed_icon


def action_icon(button, symbol, *, primary=False):
    """Mark a persistent dock command for palette changes."""
    button.setProperty("actionIcon", symbol)
    button.setProperty("primaryTool", primary)
    button.setIcon(themed_icon(symbol, "dark"))


def heading(layout, title, symbol):
    line = QHBoxLayout()
    badge = QLabel()
    badge.setProperty("parameterIcon", symbol)
    badge.setPixmap(themed_icon(symbol, "dark").pixmap(18, 18))
    line.addWidget(badge)
    heading = QLabel(title)
    heading.setObjectName("parameterHeading")
    line.addWidget(heading, 1)
    layout.addLayout(line)


def group(layout, title, symbol):
    heading(layout, title, symbol)
    form = QFormLayout()
    form.setRowWrapPolicy(QFormLayout.WrapLongRows)
    form.setVerticalSpacing(5)
    layout.addLayout(form)
    return form


class InfoButton(QToolButton):
    def __init__(self, field, title, explanation):
        super().__init__()
        self.setObjectName("parameterHelp")
        self.setAccessibleName(f"About {title}")
        self.setAccessibleDescription(explanation)
        self.setToolTip(explanation)
        action_icon(self, "info")
        self.setFixedSize(22, 22)
        self.setCursor(Qt.PointingHandCursor)
        self.setFocusPolicy(Qt.StrongFocus)
        field.setAccessibleDescription(explanation)
        if not field.toolTip():
            field.setToolTip(explanation)
        self.message = f"<b>{escape(title)}</b><br>{escape(explanation)}"
        field.setWhatsThis(self.message)
        field.installEventFilter(self)
        self.clicked.connect(self.explain)

    def explain(self):
        QWhatsThis.showText(
            self.mapToGlobal(self.rect().bottomLeft()), self.message, self
        )

    def eventFilter(self, watched, event):
        if event.type() == QEvent.KeyPress and event.key() == Qt.Key_F1:
            self.explain()
            return True
        return super().eventFilter(watched, event)


def parameter(form, label, field, tip=None):
    """Keep the editor itself in the field role for conditional rows."""
    key = label.split(" (")[0]
    tip = tip or HELP.get(key) or field.toolTip()
    if not tip:
        form.addRow(label, field)
        return
    caption = QWidget()
    row = QHBoxLayout(caption)
    row.setContentsMargins(0, 0, 0, 0)
    row.setSpacing(4)
    name = QLabel(label)
    name.setBuddy(field)
    row.addWidget(name)
    row.addWidget(InfoButton(field, label, tip))
    row.addStretch()
    if not field.accessibleName():
        field.setAccessibleName(label)
    form.addRow(caption, field)


HELP = {
    "Length": "Characteristic distance in model units. For a sweep, enter the full distance to fill with layers.",
    "strain, stress pairs": "Alternate strain and stress values in increasing strain order. Use fractions for strain and one stress unit throughout.",
    "Problem type": "Analysis to check against solver capabilities, for example modal.",
    "Provided items": "List the model inputs already defined, separated by commas. For example, material:elastic, bc:fixed.",
    "Deck": "Paste solver input lines to check keywords and references before running the case.",
    "Log": "Paste solver output to locate warnings, errors and any associated element or node numbers.",
    "name, low, high per line": "Enter one parameter range per line. For example, width, 10, 20 varies width between 10 and 20.",
    "Dead load": "Permanent load before applying its factor. Use the same units as the wind load.",
    "Wind load": "Wind load at the end of the ramp, before applying its factor.",
    "name = expression": "Define one variable per line. Use its name in another expression, for example area = width * height.",
    "time, value pairs": "Alternate sample times and signal values at equal time intervals. Times in seconds give frequencies in hertz.",
    "JSON": "Map each extension name to its settings to check for conflicts such as two shortcuts using the same key.",
    "JSON [context, key, action]": "List triples of shortcut scope, key combination and action. The scope determines where the binding is active.",
    "Text": "Paste a log to preview redactions. Check the result for sensitive information before sharing.",
    "Width": "Horizontal size of the rectangle before applying an expression.",
    "Height": "Vertical size of the rectangle before applying an expression.",
    "Width expression": "Leave blank to use the numeric width. Enter a formula to constrain it.",
    "Height expression": "Use w / 2 for a height equal to half the width. Leave blank to use the numeric height.",
    "JSON name: points": "Map each part name to a list of x, y, z points. Overlapping bounds identify possible interference.",
    "JSON blocks and links": "Give each block its three division counts. Each link pairs a block and axis with the matching block and axis.",
    "JSON feature: reads": "Map each feature to the list of earlier features it depends on. Use an empty list for a base feature.",
    "Smallest useful size": "Features smaller than this length are candidates for removal before meshing.",
    "Vertices JSON": "List x, y, z coordinate triples to check for vertices within the sewing tolerance.",
    "Polygon JSON": "List the x, y corners in boundary order to define the area to hatch.",
    "JSON field: reads": "Map each derived field to its input names to see which results need recalculation after an edit.",
    "σx": "Normal stress along x. Use positive values for tension and negative values for compression.",
    "σy": "Normal stress along y. Use the same stress units as the x component.",
    "σz": "Normal stress along z. Set to zero for plane stress in the xy plane.",
    "τxy": "Shear stress acting along y on the face normal to x. Enter stress, not shear strain.",
    "τyz": "Shear stress acting along z on the face normal to y. Use zero for plane stress in the xy plane.",
    "τzx": "Shear stress acting along x on the face normal to z. Use zero for plane stress in the xy plane.",
    "Shapes JSON": "Each column represents one mode. Keep the same row order for both sets of degrees of freedom.",
    "Other shapes JSON": "Enter the second set of mode shapes as columns to compare with the first set.",
    "Mode amplitude": "Scale the displayed deformation without changing the underlying mode shape.",
    "Phase": "Position within one oscillation cycle in degrees. A full cycle is 360 degrees.",
    "Frames in the sweep": "Number of images in the animation. More frames make the motion smoother.",
    "Video file": "Destination path for the rendered movie.",
    "Modal frequencies": "Enter one frequency in hertz for each selected mode of set A, in selection order.",
    "Drive node": "Node index where the excitation is applied.",
    "Response node": "Node index where the frequency response is evaluated.",
    "Sweep: from, to, points": "Enter the lower frequency, upper frequency and sample count. Use more points to resolve narrow peaks.",
    "Flow direction": "Axis along which the fluid moves. Use the vector below for an oblique flow.",
    "Flow vector": "Enter three direction components or leave blank to use the selected axis.",
    "Upstream": "Clearance between the inlet and the body, measured in body lengths.",
    "Downstream": "Space behind the body for the wake to develop, in body lengths.",
    "Lateral": "Side clearance around the body, in body lengths.",
    "Top face": "Identify one outer face of the thin wall to locate the middle surface.",
    "Bottom face": "Select the opposing face of the same wall.",
    "Start": "Simulation time of the first frame.",
    "End": "Simulation time of the final frame.",
    "Frames per second": "Number of frames displayed in one second of playback.",
    "Folder": "Directory for the individual rendered frames.",
    "Result field": "Name of the field to evaluate when combining load cases.",
    "At time": "Time at which to evaluate the load functions.",
    "Xt": "Tensile strength parallel to the fibres. Use a positive stress magnitude.",
    "Xc": "Compressive strength parallel to the fibres. Enter a positive magnitude.",
    "Yt": "Tensile strength perpendicular to the fibres.",
    "Yc": "Compressive strength perpendicular to the fibres. Enter a positive magnitude.",
    "S": "In-plane shear strength used to evaluate failure in each ply.",
    "Ply thickness": "Thickness of one ply. The stack thickness is the sum of all plies.",
    "Ply angles": "Fibre angles in degrees, listed from the bottom ply to the top.",
    "Mirror": "Use 1 to repeat the sequence in reverse order for a symmetric stack, or 0 to keep the list as entered.",
    "Field": "Select a vector point field such as velocity to determine flow direction.",
    "Velocity": "Speed of the fluid relative to the surface.",
    "Thermal diffusivity": "Rate of temperature diffusion through the fluid. Use area per unit time.",
    "Total thickness": "Combined depth of all layers measured from the wall.",
    "First layer": "Thickness of the first layer before applying the growth ratio.",
    "Force x": "Total load along x before distribution across the pattern.",
    "Force y": "Total load along y before distribution across the pattern.",
    "Moment": "Turning load about the group centroid in units of force times length.",
    "MAC threshold": "Minimum similarity for pairing mode shapes. One indicates perfect correlation.",
    "Name": "Identifier used to refer to this function when combining loads.",
    "Title": "Drawing name to display in the exported title block.",
    "Kind": "Choose how the values are defined.",
    "Spacing": "Distance between consecutive hatch lines.",
    "Angle": "Direction of the hatch lines in degrees.",
    "Angular rate": "Rotation per unit time of the example vector field.",
    "Seed radius": "Starting distance from the axis of rotation.",
    "Steps": "Number of integration increments to take.",
    "Tolerance": "Distance used to decide whether two parts overlap.",
    "Samples or levels": "Number of samples for Latin designs or number of levels per parameter for factorial designs.",
    "Sewing tolerance": "Largest gap considered when matching surface vertices.",
    "Hole diameters": "List the diameters to compare against the smallest useful feature.",
    "Smallest span": "Shortest in-plane length used to estimate whether the wall is thin.",
    "Thickness": "Wall thickness used to assess a shell idealisation.",
    "Dead factor": "Multiplier applied to the permanent load.",
    "Wind factor": "Multiplier applied to the time-dependent wind load.",
    "Wind ramp end": "Time when the wind load reaches its full magnitude.",
    "Time": "Instant at which to evaluate the load combination.",
    "Changed field": "Field whose dependent quantities should be marked stale.",
    "Roll back to": "Choose a feature at which to stop evaluating the feature tree.",
    "Suppress": "Name the feature to disable when checking dependencies.",
    "Target y+": "Dimensionless distance to the wall at the first cell. Choose a target for your turbulence model. Lower values require a thinner first layer.",
    "Flow velocity": "Fluid speed relative to the wall. This affects the Reynolds number and the estimated wall shear or heat transfer.",
    "Flow length": "Distance along the surface used to estimate the Reynolds number and heat transfer.",
    "Reference length": "Characteristic flow distance used to calculate the Reynolds number. Use the same length units as the layer thickness.",
    "Kinematic viscosity": "Dynamic viscosity divided by fluid density. Use the value at the operating temperature.",
    "Fluid thermal diffusivity": "How quickly heat spreads through the fluid. Divide conductivity by density and specific heat.",
    "Fluid conductivity": "Ability of the fluid to conduct heat. Used to convert the Nusselt number to a film coefficient.",
    "Solid conductivity": "How easily heat moves through the solid. A higher conductivity reduces internal temperature differences.",
    "Solid density": "Mass per unit volume. Larger values increase thermal inertia.",
    "Solid specific heat": "Energy needed to warm one kilogram by one kelvin. A larger value slows the temperature response.",
    "Solid volume": "Volume of material being heated. Together with the wetted area it sets the characteristic thermal length.",
    "Wetted area": "Include only the surface in contact with the fluid. This area controls how much heat can be exchanged.",
    "Mesh size": "Smallest relevant cell spacing. Halving it reduces the explicit diffusion time step by a factor of four.",
    "Growth ratio": "Thickness multiplier between neighbouring layers. At 1.2 each layer is 20% thicker than the previous one.",
    "Stack thickness": "Total depth of all layers measured normal to the wall. Leave space for the core mesh.",
    "Core mesh size": "Target element length beyond the layers. Compare this with the last layer to avoid an abrupt size change.",
    "First height": "Thickness of the layer touching the wall. Use it when solving for another stack parameter.",
    "Layer count": "Number of layers between the wall and the core mesh.",
    "Solve the stack for": "Choose the unknown. The other stack parameters supply the constraints.",
    "Wall region": "Named surface region where layers should grow. Check the normals before extrusion.",
    "Symmetry plane": "Enter a point and a normal as six numbers. For example, 0 0 0 0 1 0 holds points on the plane y = 0.",
    "Channel gap": "Clearance between opposing walls. Check whether their layer stacks fit without overlap.",
    "Layer roles": "Assign named regions as walls, excluded surfaces or symmetry boundaries.",
    "Selected facets as": "Give the picked facets a region name before assigning a role.",
    "Role of those facets": "Wall facets grow layers. Excluded and symmetry facets do not.",
    "Point / start": "Enter x y z in model coordinates. A line source also needs an endpoint.",
    "Line end": "Coordinates of the second endpoint. Sizing applies along the entire segment.",
    "Size": "Target edge length at this source in model units. Smaller values request finer elements.",
    "Growth": "Increase in target length per unit distance outside the source radius. Smaller values spread refinement farther.",
    "Background": "Target edge length far from the sources. It caps the size as distance increases.",
    "Pattern": "Use circular for equally spaced bolts or listed to enter one x y position per line.",
    "Centre x": "Horizontal coordinate of the bolt circle centre.",
    "Centre y": "Vertical coordinate of the bolt circle centre.",
    "Pattern radius": "Distance from the pattern centre to each bolt centre. Use half the pitch circle diameter.",
    "Fasteners": "Number of equally spaced positions around the circle.",
    "Count": "Number of fasteners around the circle.",
    "Start angle": "Rotation of the first fastener from the positive x axis in degrees.",
    "Force Fx": "Total horizontal load on the group. A negative value reverses its direction.",
    "Force Fy": "Total vertical load on the group. A negative value reverses its direction.",
    "Moment about centroid": "Turning moment about the group centre. Use force times the same length unit as the pattern.",
    "Diameter": "Bolt diameter used with plate thickness to estimate the bearing area.",
    "Plate thickness": "Thickness of material bearing against each bolt. A thinner plate increases bearing stress.",
    "Torque": "Tightening torque used to estimate preload. Leave at zero to omit tightening.",
    "E1": "Young’s modulus along the fibres. Use the same stress units for all ply properties.",
    "E2": "Young’s modulus transverse to the fibres in the ply plane.",
    "G12": "In-plane shear modulus. It controls resistance to shearing along the fibre axes.",
    "nu12": "Major Poisson ratio. It relates transverse contraction to extension along the fibres.",
    "Strain ex ey gxy": "Enter two normal strains and the engineering shear strain as fractions. For example, 0.001 0 0 applies 0.1% extension along x.",
    "Plan": "Latin sampling spreads runs through the ranges. Factorial evaluates every combination of levels.",
    "Runs": "Number of Latin hypercube samples. The same seed reproduces the same design.",
    "Levels": "Values per parameter. Three levels for four parameters generate 81 combinations.",
    "Seed": "Random starting value. Reuse it to reproduce a Latin hypercube design.",
    "Point field": "Scalar quantity sampled at each position along the path.",
    "Samples": "Number of positions along the path. More samples give a denser profile without refining the mesh.",
    "Seed start": "First point of the seed line, in model coordinates x y z.",
    "Seed end": "Last point of the seed line. Move either endpoint with Handles to change the release region.",
    "Seeds": "Number of starting locations. More seeds reveal more flow paths and increase tracing time.",
    "Step": "Integration increment. Reduce it to follow tight curves more closely.",
    "Max steps": "Maximum integration steps for each line. Increase this if traces stop before reaching the boundary.",
    "Release time": "Simulation time when a particle starts moving. Leave blank to use the first frame or the last for backward tracing.",
    "Observe at": "Simulation time at which to display released particles. Leave blank for the last recorded time.",
    "Releases": "Number of particles released per seed over the selected time interval.",
    "Seed shape": "Distribute starting points along a line, around a ring or across a patch or grid.",
    "Clip seeds to": "Limit starting locations to a named region or enter box x0 y0 z0 x1 y1 z1.",
    "Ring radius": "Distance from the ring centre to each starting point.",
    "Source": "Check one history or combine simulated histories with compatible units.",
    "Limit": "Upper detects high values, lower detects low values and band detects excursions outside both bounds.",
    "Upper": "Values above this threshold start an upper excursion. Use the units of the selected history.",
    "Lower": "Values below this threshold start a lower excursion. Use the units of the selected history.",
    "Hysteresis": "How far the signal must return inside the limit before an event ends. This prevents noise from splitting one event.",
    "Min. duration": "Ignore excursions shorter than this interval in simulation time. Zero keeps even short peaks.",
    "Crossings": "Linear estimates crossing times between samples. Hold changes the value at the next recorded sample.",
    "Combine": "Any accepts one affected source. All requires overlap. Sequence checks the sources in order.",
    "Sequence interval": "Largest allowed time between successive event starts in a sequence.",
    "Lead-in": "Simulation time to include before the event starts.",
    "Follow-up": "Simulation time to include after the event ends when setting the playback range.",
    "Origin": "Enter x y z for a point on the cutting plane.",
    "Normal": "Direction perpendicular to the cutting plane. Use 0 0 1 for a cut parallel to the XY plane.",
    "Revision": "Drawing identifier printed in the section title block.",
    "Match threshold": "Minimum modal assurance criterion for a match. Values near one require very similar mode shapes.",
    "Damping ratio": "Fraction of critical damping. For example, 0.02 means 2% damping.",
    "Offset strain": "Strain offset used to estimate yield. Enter 0.002 for a 0.2% offset.",
    "Poisson ratio": "Ratio of lateral contraction to axial extension under uniaxial tension.",
    "Merge tolerance": "Maximum separation at which vertices can be merged. Keep this below the smallest gap to preserve.",
    "Seam tolerance": "Maximum gap to consider when looking for matching surface seams.",
    "Preview from": "First time shown in the function preview.",
    "Preview to": "Last time shown in the function preview.",
    "Frame width": "Horizontal pixel count of each rendered frame.",
    "Frame height": "Vertical pixel count of each rendered frame.",
}
