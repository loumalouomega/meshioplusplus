"""Task menus and progressive disclosure for the desktop tool panels."""

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractButton,
    QHBoxLayout,
    QLabel,
    QSizePolicy,
    QTableWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .appearance import _THEME_TOKENS
from .appearance import icon as primary_icon
from .appearance import themed_icon


def section(layout, title, *, toggle=None):
    """Keep the original controls alive when a section is closed."""
    if toggle is None:
        toggle = QToolButton()
    toggle.setObjectName("toolSection")
    toggle.setText(title)
    toggle.setAccessibleName(title)
    toggle.setCheckable(True)
    toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
    toggle.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
    toggle.setArrowType(Qt.RightArrow)
    toggle.setFocusPolicy(Qt.StrongFocus)
    layout.addWidget(toggle)
    body = QWidget()
    body.hide()
    layout.addWidget(body)
    contents = QVBoxLayout(body)
    contents.setContentsMargins(10, 4, 2, 6)

    def reveal(opened):
        toggle.setArrowType(Qt.DownArrow if opened else Qt.RightArrow)
        body.setVisible(opened)

    toggle.toggled.connect(reveal)
    return contents


# Each entry shares its action with command search and quick access.
TOOLS = {
    "Geometry": {
        "holes": (
            "probe",
            "recognise_button",
            "Find the drilled holes and their patterns",
        ),
        "drawing sheet": (
            "frame",
            "start_button",
            "Start a sheet, add views, annotate, check and export.",
        ),
        "fluid passage": (
            "frame",
            "extract_button",
            "Find openings, name the ports, then extract the passage.",
        ),
        "mates and motion": (
            "frame",
            "define_button",
            "Define parts, add occurrences, mate them and check clearance.",
        ),
        "cad simplification": (
            "frame",
            "find_button",
            "Set the target size and keep rules, then remove approved features.",
        ),
        "design constraints": (
            "frame",
            "solve_button",
            "Name the parameters, solve, then edit dimensions or switch configuration.",
        ),
        "sketch drawing": (
            "edges",
            "start_button",
            "Choose a plane, type shapes, check defects, then sweep the domains.",
        ),
        "review": (
            "quality_check",
            "compare_button",
            "Compare two revisions, then check which faces of the skin are loaded.",
        ),
        "sketch": (
            "edges",
            "solve_button",
            "Enter points and constraints, then solve the outline before creating a part.",
        ),
        "features": (
            "tree",
            "add_button",
            "Add features in order and check which later operations depend on them.",
        ),
        "assembly": (
            "volume",
            "check_button",
            "Choose two parts to check their placement and possible overlap.",
        ),
        "surface preparation": (
            "skin",
            "find_button",
            "Check thickness and locate seams before joining surfaces.",
        ),
        "topology": (
            "layers",
            "button",
            "Review shared boundaries before merging nearby nodes.",
        ),
        "section": (
            "slice",
            "cut_button",
            "Choose a plane to cut the surface. Add dimensions before exporting the drawing.",
        ),
    },
    "Mesh": {
        "large model view": (
            "frame",
            "run_button",
            "Estimate, open in stages and let detail follow the camera.",
        ),
        "vortex views": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "integration points": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "derived data": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "design exploration runs": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "stage orchestration": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "deck audit": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "thermal flow case": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "connections design": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "load schedule": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "layups": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "material tables": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "problem form": (
            "frame",
            "run_button",
            "Edit the example arguments and run the check.",
        ),
        "failure clusters": (
            "frame",
            "check_button",
            "Find failing clusters, brush intervals and adapt one with a budget.",
        ),
        "patch repair": (
            "frame",
            "start_button",
            "Start from failing angles, rank trials and commit one edit.",
        ),
        "layer inspection": (
            "frame",
            "preview_button",
            "Preview fronts on a section, count layers and compare wall y+.",
        ),
        "block editor": (
            "frame",
            "template_button",
            "Make a template or add blocks, set counts, inspect and mesh.",
        ),
        "sizing rules": (
            "frame",
            "setup_button",
            "Set the background, add or derive rules, inspect and translate them.",
        ),
        "size field": (
            "points",
            "add_button",
            "Place a source, set its target size and preview the field on the mesh.",
        ),
        "boundary layer": (
            "layers",
            "button",
            "Start with the flow conditions and target y+ to estimate layer heights.",
        ),
        "blocking": (
            "wire",
            "add_button",
            "Add blocks and link their faces to check matching divisions.",
        ),
        "surgery": (
            "free_edges",
            "find_button",
            "Find open loops and inspect the boundary before filling a hole.",
        ),
        "acceptance": (
            "quality_check",
            "check_button",
            "Add a quality criterion, then check the mesh and select failing cells.",
        ),
    },
    "Materials and loads": {
        "material curve": (
            "plots",
            "fit_button",
            "Enter strain and stress pairs to fit a material law.",
        ),
        "beam section": (
            "beam",
            "button",
            "Choose the profile and dimensions to calculate section properties.",
        ),
        "laminate": (
            "layers",
            "button",
            "Enter ply properties and stacking order from bottom to top.",
        ),
        "load functions": (
            "history",
            "save_button",
            "Save a named time function before combining or distributing loads.",
        ),
        "connectors": (
            "link",
            "button",
            "Check the endpoints and constrained directions of a connection.",
        ),
        "fasteners": (
            "points",
            "analyse_button",
            "Define the bolt pattern and loading to identify the critical fastener.",
        ),
        "thermal setup": (
            "heat",
            "button",
            "Enter flow and material properties to estimate heat transfer.",
        ),
    },
    "Solver and studies": {
        "case readiness": (
            "quality_check",
            "check_button",
            "Check for missing inputs before preparing a solver case.",
        ),
        "deck": (
            "table",
            "open_button",
            "Open a keyword deck to review its blocks and round-trip checks.",
        ),
        "job graph": (
            "pipeline",
            "plan_button",
            "Describe each stage and its dependencies, then preview the run order.",
        ),
        "solver log": (
            "console",
            "parse_button",
            "Load or paste a solver log to trace messages to model entities.",
        ),
        "restart": (
            "reverse",
            "check_button",
            "Compare the parent run with the proposed restart settings.",
        ),
        "study": (
            "table",
            "plan_button",
            "Define parameter ranges to preview the cases in a study.",
        ),
    },
    "Results and plots": {
        "report": (
            "table",
            "copy_button",
            "Read the report and warnings of the last operation",
        ),
        "analysis": ("analysis", "run_signal", ""),
        "events": (
            "events",
            "find",
            "Choose a history or use selected cells. Select an event to seek to its start.",
        ),
        "envelope": (
            "envelope",
            "build",
            "Compare a field across cases or time steps to locate extremes.",
        ),
        "linked plots": (
            "plots",
            "build_button",
            "Group histories by field and inspect them at a shared time.",
        ),
        "modal": (
            "wave",
            "compare_button",
            "Select modes in both sets to compare their shapes.",
        ),
        "streamlines": (
            "flow",
            "trace_button",
            "Choose a vector field and preview the seed line before tracing.",
        ),
        "path probe": (
            "probe",
            "probe_button",
            "Define the path and sample a field. Drag across the chart to highlight an interval.",
        ),
        "nodal recovery": (
            "points",
            "recover_button",
            "Average cell values at nodes or inspect raw integration points.",
        ),
        "derived fields": (
            "operation",
            "define_button",
            "Name an expression and check its dependencies before evaluation.",
        ),
        "presentation plan": (
            "presentation",
            "plan_button",
            "Plan frames and timed labels before rendering.",
        ),
    },
    "Workflows and learning": {
        "workflow_tools": ("workflow_tools", None, ""),
        "workflow_builder": (
            "workflow_builder",
            "promote_button",
            "Select recorded commands to turn them into reusable steps.",
        ),
        "tutorials": (
            "start",
            "start_button",
            "Choose an exercise and follow the steps on a practice model.",
        ),
        "sample gallery": (
            "scenes",
            "open_button",
            "Open a sample and compare it with its expected results.",
        ),
        "extensions": (
            "operation",
            "example_button",
            "Inspect registered commands or create an example extension.",
        ),
        "project recovery": (
            "project",
            "compare_button",
            "Compare revisions before opening a saved or recovered copy.",
        ),
    },
}


def install(window, menu, docks):
    window.tool_icons = []
    window.panel_menus = {}
    for group, tools in TOOLS.items():
        submenu = menu.addMenu(group)
        window.panel_menus[group] = submenu
        window.tool_icons.append((submenu.menuAction(), next(iter(tools.values()))[0]))
        for key, (symbol, primary, hint) in tools.items():
            dock = docks[key]
            action = dock.toggleViewAction()
            submenu.addAction(action)
            window.tool_icons.append((action, symbol))
            if primary:
                button = getattr(dock, primary)
                button.setProperty("primaryTool", True)
                window.tool_icons.append((button, symbol))
            if hint:
                layout = dock.widget().layout()
                header = QWidget()
                header.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Maximum)
                row = QHBoxLayout(header)
                row.setContentsMargins(0, 0, 0, 0)
                badge = QLabel()
                badge.setObjectName("toolBadge")
                window.tool_icons.append((badge, symbol))
                row.addWidget(badge, 0, Qt.AlignVCenter)
                guide = QLabel(hint)
                guide.setObjectName("toolGuide")
                guide.setWordWrap(True)
                guide.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred)
                row.addWidget(guide, 1, Qt.AlignVCenter)
                row.setAlignment(Qt.AlignTop)
                layout.insertWidget(0, header)
            for name, glyph in (
                ("refresh_button", "reset"),
                ("export_button", "export"),
                ("pick_button", "query"),
                ("preview_button", "frame"),
                ("clear_button", "close"),
                ("save_button", "save"),
                ("load_button", "open"),
                ("show_button", "frame"),
            ):
                control = getattr(dock, name, None)
                if control is not None and not control.property("primaryTool"):
                    window.tool_icons.append((control, glyph))
            for table in dock.findChildren(QTableWidget):
                table.setAlternatingRowColors(True)
                table.setShowGrid(False)
                table.horizontalHeader().setStretchLastSection(True)
    # Include standalone panels such as Selection Sets and Solver Runs too.
    for label in window.findChildren(QLabel):
        if symbol := label.property("parameterIcon"):
            window.tool_icons.append((label, symbol))
    for button in window.findChildren(QAbstractButton):
        if symbol := button.property("actionIcon"):
            window.tool_icons.append((button, symbol))
    update_icons(window, window.theme)


def update_icons(window, theme):
    cache = {}
    for target, symbol in window.tool_icons:
        if symbol not in cache:
            cache[symbol] = themed_icon(symbol, theme)
        icon = cache[symbol]
        if target.property("primaryTool"):
            target.setIcon(primary_icon(symbol, _THEME_TOKENS[theme]["hi_text"]))
        elif isinstance(target, QLabel):
            size = 18 if target.property("parameterIcon") else 24
            target.setPixmap(icon.pixmap(size, size))
        else:
            target.setIcon(icon)
