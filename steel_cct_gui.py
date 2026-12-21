"""Dear PyGui interface for the steel CCT predictor."""

import copy
import math
import re

import dearpygui.dearpygui as dpg

from steel_cct_predictor import (
    ae1_calc,
    ae3_calc,
    cct_fractions,
    round_up,
    steel_cct_calculator,
)

ELEMENTS = [
    "C",
    "Si",
    "Mn",
    "Ni",
    "Cr",
    "Mo",
    "V",
    "Cu",
    "Al",
    "Ti",
    "Co",
    "W",
    "P",
    "As",
]
DEFAULT_COMPOSITION = {element: 0.0 for element in ELEMENTS}
DEFAULT_GRAIN_SIZE = 10
DEFAULT_RATES = (
    "0.01, 0.02, 0.03, 0.04, 0.05, 0.06,\n"
    "0.07, 0.08, 0.09, 0.1, 0.2, 0.3,\n"
    "0.4, 0.5, 0.6, 0.7, 0.8, 0.9,\n"
    "1, 2, 3, 4, 5, 6, 7, 8, 9, 10,\n"
    "20, 30, 40, 50, 60, 70, 80,\n"
    "90, 100, 200, 300, 400, 500"
)
KEY_RATES = (0.01, 0.1, 1.0, 10.0, 100.0)

DARK_PALETTE = {
    "window_bg": (23, 24, 30, 255),
    "child_bg": (30, 31, 38, 255),
    "popup_bg": (30, 31, 38, 255),
    "frame_bg": (51, 52, 58, 255),
    "frame_bg_hovered": (65, 66, 74, 255),
    "frame_bg_active": (80, 82, 92, 255),
    "button": (58, 59, 68, 255),
    "button_hovered": (72, 74, 86, 255),
    "button_active": (90, 92, 110, 255),
    "header": (58, 59, 68, 255),
    "header_hovered": (72, 74, 86, 255),
    "header_active": (90, 92, 110, 255),
    "text": (235, 235, 240, 255),
    "text_disabled": (150, 150, 160, 255),
    "border": (90, 90, 100, 255),
    "separator": (80, 80, 90, 255),
    "scrollbar_bg": (20, 20, 25, 255),
    "scrollbar_grab": (80, 80, 90, 255),
    "scrollbar_grab_hovered": (100, 100, 112, 255),
    "scrollbar_grab_active": (120, 120, 135, 255),
    "table_border_light": (80, 80, 90, 255),
    "table_border_strong": (120, 120, 130, 255),
    "table_header_bg": (40, 41, 50, 255),
    "table_row_bg": (0, 0, 0, 0),
    "table_row_bg_alt": (255, 255, 255, 8),
    "accent": (80, 150, 240, 255),
    "selection": (80, 120, 200, 100),
    "muted_text": (170, 172, 182, 255),
    "status_success": (140, 220, 150, 255),
    "status_error": (240, 110, 110, 255),
    "ae_line": (225, 225, 230, 255),
    "plot_bg": (30, 32, 40, 255),
    "plot_border": (90, 90, 100, 255),
    "plot_grid": (70, 72, 84, 255),
    "plot_text": (220, 220, 230, 255),
    "plot_tick": (220, 220, 230, 255),
    "plot_legend_bg": (30, 31, 38, 230),
    "plot_legend_border": (90, 90, 100, 255),
    "plot_legend_text": (235, 235, 240, 255),
    "plot_crosshairs": (200, 200, 200, 255),
}

LIGHT_PALETTE = {
    "window_bg": (245, 246, 250, 255),
    "child_bg": (252, 252, 255, 255),
    "popup_bg": (250, 250, 255, 255),
    "frame_bg": (232, 234, 240, 255),
    "frame_bg_hovered": (220, 223, 232, 255),
    "frame_bg_active": (205, 210, 224, 255),
    "button": (214, 219, 232, 255),
    "button_hovered": (196, 204, 224, 255),
    "button_active": (178, 189, 214, 255),
    "header": (226, 230, 240, 255),
    "header_hovered": (210, 216, 231, 255),
    "header_active": (190, 200, 222, 255),
    "text": (30, 34, 46, 255),
    "text_disabled": (120, 126, 140, 255),
    "border": (170, 176, 190, 255),
    "separator": (190, 196, 208, 255),
    "scrollbar_bg": (230, 232, 240, 255),
    "scrollbar_grab": (170, 178, 195, 255),
    "scrollbar_grab_hovered": (150, 160, 180, 255),
    "scrollbar_grab_active": (130, 142, 165, 255),
    "table_border_light": (205, 210, 220, 255),
    "table_border_strong": (160, 168, 184, 255),
    "table_header_bg": (230, 234, 244, 255),
    "table_row_bg": (0, 0, 0, 0),
    "table_row_bg_alt": (30, 40, 70, 12),
    "accent": (30, 100, 200, 255),
    "selection": (120, 160, 230, 100),
    "muted_text": (95, 102, 118, 255),
    "status_success": (25, 125, 55, 255),
    "status_error": (190, 40, 40, 255),
    "ae_line": (70, 74, 86, 255),
    "plot_bg": (255, 255, 255, 255),
    "plot_border": (150, 156, 170, 255),
    "plot_grid": (215, 218, 226, 255),
    "plot_text": (40, 44, 56, 255),
    "plot_tick": (40, 44, 56, 255),
    "plot_legend_bg": (255, 255, 255, 235),
    "plot_legend_border": (160, 166, 180, 255),
    "plot_legend_text": (30, 34, 46, 255),
    "plot_crosshairs": (100, 105, 115, 255),
}

THEME_PALETTES = {
    "dark": DARK_PALETTE,
    "light": LIGHT_PALETTE,
}
THEME_TAGS = {
    "dark": "theme_dark",
    "light": "theme_light",
}
THEME_AE_COLOR_TAG = "theme_ae_line_color"

UI_THEME_COLORS = (
    (dpg.mvThemeCol_WindowBg, "window_bg"),
    (dpg.mvThemeCol_ChildBg, "child_bg"),
    (dpg.mvThemeCol_PopupBg, "popup_bg"),
    (dpg.mvThemeCol_FrameBg, "frame_bg"),
    (dpg.mvThemeCol_FrameBgHovered, "frame_bg_hovered"),
    (dpg.mvThemeCol_FrameBgActive, "frame_bg_active"),
    (dpg.mvThemeCol_Button, "button"),
    (dpg.mvThemeCol_ButtonHovered, "button_hovered"),
    (dpg.mvThemeCol_ButtonActive, "button_active"),
    (dpg.mvThemeCol_Header, "header"),
    (dpg.mvThemeCol_HeaderHovered, "header_hovered"),
    (dpg.mvThemeCol_HeaderActive, "header_active"),
    (dpg.mvThemeCol_Text, "text"),
    (dpg.mvThemeCol_TextDisabled, "text_disabled"),
    (dpg.mvThemeCol_Border, "border"),
    (dpg.mvThemeCol_Separator, "separator"),
    (dpg.mvThemeCol_ScrollbarBg, "scrollbar_bg"),
    (dpg.mvThemeCol_ScrollbarGrab, "scrollbar_grab"),
    (dpg.mvThemeCol_ScrollbarGrabHovered, "scrollbar_grab_hovered"),
    (dpg.mvThemeCol_ScrollbarGrabActive, "scrollbar_grab_active"),
    (dpg.mvThemeCol_TableBorderLight, "table_border_light"),
    (dpg.mvThemeCol_TableBorderStrong, "table_border_strong"),
    (dpg.mvThemeCol_TableHeaderBg, "table_header_bg"),
    (dpg.mvThemeCol_TableRowBg, "table_row_bg"),
    (dpg.mvThemeCol_TableRowBgAlt, "table_row_bg_alt"),
    (dpg.mvThemeCol_TitleBg, "window_bg"),
    (dpg.mvThemeCol_TitleBgActive, "window_bg"),
    (dpg.mvThemeCol_TitleBgCollapsed, "window_bg"),
    (dpg.mvThemeCol_ResizeGrip, "scrollbar_grab"),
    (dpg.mvThemeCol_ResizeGripHovered, "scrollbar_grab_hovered"),
    (dpg.mvThemeCol_ResizeGripActive, "scrollbar_grab_active"),
    (dpg.mvThemeCol_CheckMark, "accent"),
    (dpg.mvThemeCol_InputTextCursor, "text"),
    (dpg.mvThemeCol_TextSelectedBg, "selection"),
)

PLOT_THEME_COLORS = (
    (dpg.mvPlotCol_PlotBg, "plot_bg"),
    (dpg.mvPlotCol_PlotBorder, "plot_border"),
    (dpg.mvPlotCol_FrameBg, "plot_bg"),
    (dpg.mvPlotCol_AxisBg, "plot_bg"),
    (dpg.mvPlotCol_AxisBgHovered, "plot_bg"),
    (dpg.mvPlotCol_AxisBgActive, "plot_bg"),
    (dpg.mvPlotCol_AxisGrid, "plot_grid"),
    (dpg.mvPlotCol_AxisText, "plot_text"),
    (dpg.mvPlotCol_AxisTick, "plot_tick"),
    (dpg.mvPlotCol_TitleText, "plot_text"),
    (dpg.mvPlotCol_LegendBg, "plot_legend_bg"),
    (dpg.mvPlotCol_LegendBorder, "plot_legend_border"),
    (dpg.mvPlotCol_LegendText, "plot_legend_text"),
    (dpg.mvPlotCol_InlayText, "plot_text"),
    (dpg.mvPlotCol_Crosshairs, "plot_crosshairs"),
    (dpg.mvPlotCol_Selection, "selection"),
    (dpg.mvPlotCol_Line, "plot_text"),
    (dpg.mvPlotCol_MarkerFill, "plot_text"),
    (dpg.mvPlotCol_MarkerOutline, "plot_text"),
    (dpg.mvPlotCol_ErrorBar, "plot_text"),
    (dpg.mvPlotCol_Fill, "selection"),
)

ELEMENT_INPUT_TAGS = {
    element: f"composition_{element}" for element in ELEMENTS
}
GRAIN_SIZE_TAG = "grain_size_input"
RATES_TAG = "rates_input"
STATUS_TAG = "status_text"
PLOT_TAG = "cct_plot"
PLOT_X_AXIS_TAG = "cct_plot_x_axis"
PLOT_Y_AXIS_TAG = "cct_plot_y_axis"
FRACTIONS_TABLE_TAG = "fractions_table"
THEME_CHECKBOX_TAG = "light_theme_checkbox"
SUBTITLE_TAG = "subtitle_text"
RATES_HINT_TAG = "rates_hint_text"
FRACTIONS_HINT_TAG = "fractions_hint_text"
MUTED_TEXT_TAGS = (SUBTITLE_TAG, RATES_HINT_TAG, FRACTIONS_HINT_TAG)

PHASE_ORDER = ["f", "p", "bu", "bl", "m"]
PHASE_LABELS = {
    "f": "Ferrite",
    "p": "Pearlite",
    "b": "Bainite",
    "bu": "Upper bainite",
    "bl": "Lower bainite",
    "m": "Martensite",
}
PHASE_COLORS = {
    "f": (70, 130, 180, 255),
    "p": (186, 85, 211, 255),
    "b": (210, 105, 30, 255),
    "bu": (244, 164, 96, 255),
    "bl": (210, 105, 30, 255),
    "m": (60, 179, 113, 255),
}
FRACTION_COLUMNS = ["Xf", "Xp", "Xbu", "Xbl", "Xm", "Xa"]
FRACTION_LABELS = ["f", "p", "bu", "bl", "m", "a"]


def parse_rates(text):
    """Parse and validate cooling rates from a text string."""
    tokens = [
        token for token in re.split(r"[,;\s]+", text.strip()) if token
    ]
    if not tokens:
        raise ValueError("Enter at least one cooling rate.")
    rates = []
    for token in tokens:
        try:
            rate = float(token)
        except ValueError as exc:
            raise ValueError(f"Invalid cooling rate: {token!r}") from exc
        if not math.isfinite(rate) or rate <= 0:
            raise ValueError(
                "Cooling rates must be positive finite numbers."
            )
        rates.append(rate)
    return sorted(set(rates))


def build_composition(values):
    """Validate element values and return a composition dictionary."""
    comp = {}
    for element in ELEMENTS:
        value = float(values[element])
        if not math.isfinite(value) or value < 0:
            raise ValueError(
                f"{element} must be a non-negative number."
            )
        comp[element] = value
    if comp["C"] <= 0:
        raise ValueError("Carbon content must be greater than zero.")
    if sum(comp.values()) >= 100:
        raise ValueError(
            "Total alloy composition must be less than 100 wt.%."
        )
    return comp


def validate_grain_size(grain_size):
    """Validate the ASTM grain size number."""
    if grain_size < 1:
        raise ValueError("ASTM grain size must be at least 1.")


def read_composition():
    """Read and validate the alloy composition from the interface."""
    values = {
        element: dpg.get_value(ELEMENT_INPUT_TAGS[element])
        for element in ELEMENTS
    }
    return build_composition(values)


def compute_cct(comp, grain_size, rates):
    """Run the CCT model and return transformation data and fractions."""
    cct_data = steel_cct_calculator(
        copy.deepcopy(comp), grain_size, rates
    )
    fractions_df = cct_fractions(cct_data, rates)
    return cct_data, fractions_df


def create_themes():
    """Create the dark/light UI themes and plot series themes."""
    for name, palette in THEME_PALETTES.items():
        with dpg.theme(tag=THEME_TAGS[name]):
            with dpg.theme_component(dpg.mvAll):
                for color_id, key in UI_THEME_COLORS:
                    dpg.add_theme_color(
                        color_id,
                        palette[key],
                        category=dpg.mvThemeCat_Core,
                    )
                for color_id, key in PLOT_THEME_COLORS:
                    dpg.add_theme_color(
                        color_id,
                        palette[key],
                        category=dpg.mvThemeCat_Plots,
                    )

    colors = {
        "cooling": (224, 82, 82, 255),
    }
    colors.update(PHASE_COLORS)
    for name, color in colors.items():
        with dpg.theme(tag=f"theme_{name}"):
            with dpg.theme_component(dpg.mvAll):
                dpg.add_theme_color(
                    dpg.mvPlotCol_Line,
                    color,
                    category=dpg.mvThemeCat_Plots,
                )
                dpg.add_theme_color(
                    dpg.mvPlotCol_MarkerFill,
                    color,
                    category=dpg.mvThemeCat_Plots,
                )
                dpg.add_theme_color(
                    dpg.mvPlotCol_MarkerOutline,
                    color,
                    category=dpg.mvThemeCat_Plots,
                )

    with dpg.theme(tag="theme_ae"):
        with dpg.theme_component(dpg.mvAll):
            dpg.add_theme_color(
                dpg.mvPlotCol_Line,
                DARK_PALETTE["ae_line"],
                category=dpg.mvThemeCat_Plots,
                tag=THEME_AE_COLOR_TAG,
            )


class SteelCctApp:
    """Main window, controls, and callbacks for the CCT predictor."""

    def __init__(self):
        self.series_tags = []
        self.annotation_tags = []
        self.fraction_row_tags = []
        self.theme_name = "dark"
        self.status_is_error = False
        self.calculation_pending = False
        self.calculation_request = 0

    def build_ui(self):
        """Create the primary window and its controls."""
        with dpg.window(tag="primary_window", no_title_bar=True):
            with dpg.group(horizontal=True):
                self._build_sidebar()
                self._build_results_panel()
        self.apply_theme(self.theme_name)

    def _build_sidebar(self):
        with dpg.child_window(width=340, height=-1, border=True):
            with dpg.group(horizontal=True):
                dpg.add_text("Steel CCT Predictor")
                dpg.add_checkbox(
                    tag=THEME_CHECKBOX_TAG,
                    label="Light theme",
                    default_value=False,
                    callback=self.toggle_theme,
                )
            dpg.add_text(
                "Continuous cooling transformation curves for low-alloy "
                "steels.",
                tag=SUBTITLE_TAG,
                wrap=310,
                color=DARK_PALETTE["muted_text"],
            )
            dpg.add_separator()
            with dpg.collapsing_header(
                label="Alloy composition (wt.%)", default_open=True
            ):
                with dpg.table(
                    header_row=False,
                    width=-1,
                    policy=dpg.mvTable_SizingFixedFit,
                    borders_innerH=False,
                    borders_innerV=False,
                    borders_outerH=False,
                    borders_outerV=False,
                    no_pad_innerX=True,
                ):
                    dpg.add_table_column(
                        width_fixed=True, init_width_or_weight=24
                    )
                    dpg.add_table_column(width_stretch=True)
                    dpg.add_table_column(
                        width_fixed=True, init_width_or_weight=24
                    )
                    dpg.add_table_column(width_stretch=True)
                    for index in range(0, len(ELEMENTS), 2):
                        with dpg.table_row():
                            for element in ELEMENTS[index:index + 2]:
                                dpg.add_text(element)
                                dpg.add_input_float(
                                    tag=ELEMENT_INPUT_TAGS[element],
                                    label="",
                                    default_value=(
                                        DEFAULT_COMPOSITION[element]
                                    ),
                                    format="%.3f",
                                    step=0.0,
                                    width=-1,
                                    min_value=0.0,
                                    min_clamped=True,
                                )
            with dpg.collapsing_header(
                label="Process parameters", default_open=True
            ):
                dpg.add_input_int(
                    tag=GRAIN_SIZE_TAG,
                    label="ASTM grain size (g)",
                    default_value=DEFAULT_GRAIN_SIZE,
                    min_value=1,
                    min_clamped=True,
                    step=1,
                    width=150,
                )
                dpg.add_spacer(height=4)
                dpg.add_text("Cooling rates (°C/s)")
                dpg.add_input_text(
                    tag=RATES_TAG,
                    default_value=DEFAULT_RATES,
                    multiline=True,
                    width=-1,
                    height=110,
                )
                dpg.add_text(
                    "Separate rates with commas, spaces, or new lines.",
                    tag=RATES_HINT_TAG,
                    wrap=310,
                    color=DARK_PALETTE["muted_text"],
                )
            dpg.add_spacer(height=8)
            with dpg.group(horizontal=True):
                dpg.add_button(
                    label="Calculate",
                    width=150,
                    callback=self.calculate,
                )
                dpg.add_button(
                    label="Reset defaults",
                    width=150,
                    callback=self.reset_defaults,
                )
            dpg.add_spacer(height=6)
            dpg.add_text(
                "Enter a composition and click Calculate.",
                tag=STATUS_TAG,
                wrap=310,
                color=DARK_PALETTE["status_success"],
            )

    def _build_results_panel(self):
        with dpg.child_window(width=-1, height=-1, border=False):
            dpg.add_text("CCT Diagram")
            with dpg.plot(
                tag=PLOT_TAG,
                label="",
                height=500,
                width=-1,
                no_title=True,
            ):
                dpg.add_plot_legend(
                    location=dpg.mvPlot_Location_SouthWest
                )
                dpg.add_plot_axis(
                    dpg.mvXAxis,
                    label="Time (s)",
                    tag=PLOT_X_AXIS_TAG,
                    scale=dpg.mvPlotScale_Log10,
                    no_initial_fit=True,
                )
                dpg.add_plot_axis(
                    dpg.mvYAxis,
                    label="Temperature (°C)",
                    tag=PLOT_Y_AXIS_TAG,
                    no_initial_fit=True,
                )
            dpg.set_axis_limits(PLOT_X_AXIS_TAG, 0.01, 10000)
            dpg.set_axis_limits(PLOT_Y_AXIS_TAG, 0, 900)
            dpg.add_spacer(height=4)
            dpg.add_text("Final constituent fractions (X)")
            dpg.add_text(
                "f = ferrite, p = pearlite, bu = upper bainite, "
                "bl = lower bainite, m = martensite, a = austenite",
                tag=FRACTIONS_HINT_TAG,
                color=DARK_PALETTE["muted_text"],
            )
            with dpg.child_window(width=-1, height=-1, border=True):
                with dpg.table(
                    tag=FRACTIONS_TABLE_TAG,
                    header_row=True,
                    row_background=True,
                    resizable=True,
                    policy=dpg.mvTable_SizingStretchSame,
                    borders_innerH=True,
                    borders_outerH=True,
                    borders_innerV=True,
                    borders_outerV=True,
                    width=-1,
                ):
                    dpg.add_table_column(label="Rate (°C/s)")
                    for label in FRACTION_LABELS:
                        dpg.add_table_column(label=label)

    def calculate(self, sender=None, app_data=None, user_data=None):
        """Clear previous results and schedule a fresh calculation."""
        if self.calculation_pending:
            return
        self.calculation_pending = True
        self.calculation_request += 1
        self._clear_plot()
        self._clear_fractions()
        self._set_status("Calculating...", error=False)
        request = self.calculation_request
        dpg.set_frame_callback(
            dpg.get_frame_count() + 2,
            lambda *_: self._run_calculation(request),
        )

    def _run_calculation(self, request):
        """Read inputs, run the model, and refresh the results display."""
        if request != self.calculation_request:
            return
        try:
            comp = read_composition()
            grain_size = int(dpg.get_value(GRAIN_SIZE_TAG))
            rates = parse_rates(dpg.get_value(RATES_TAG))
            validate_grain_size(grain_size)
            cct_data, fractions_df = compute_cct(
                comp, grain_size, rates
            )
            ae3_i = ae3_calc(copy.deepcopy(comp))
            ae1_i = ae1_calc(copy.deepcopy(comp))
            if request != self.calculation_request:
                return
            self._update_plot(cct_data, ae3_i, ae1_i, rates)
            self._update_fractions(fractions_df)
            self._set_status(
                f"Calculated {len(rates)} cooling rate(s): "
                f"Ae3 = {ae3_i} °C, Ae1 = {ae1_i} °C.",
                error=False,
            )
        except Exception as exc:
            if request == self.calculation_request:
                self._set_status(f"Error: {exc}", error=True)
        finally:
            if request == self.calculation_request:
                self.calculation_pending = False

    def reset_defaults(self, sender=None, app_data=None, user_data=None):
        """Restore the default composition, grain size, and rates."""
        self.calculation_request += 1
        self.calculation_pending = False
        for element in ELEMENTS:
            dpg.set_value(
                ELEMENT_INPUT_TAGS[element], DEFAULT_COMPOSITION[element]
            )
        dpg.set_value(GRAIN_SIZE_TAG, DEFAULT_GRAIN_SIZE)
        dpg.set_value(RATES_TAG, DEFAULT_RATES)
        self._set_status("Inputs reset to defaults.", error=False)

    def toggle_theme(self, sender=None, app_data=None, user_data=None):
        """Switch between the dark and light interface themes."""
        theme_name = "light" if app_data else "dark"
        self.apply_theme(theme_name)

    def apply_theme(self, theme_name):
        """Apply the selected theme to the interface and plot."""
        self.theme_name = theme_name
        palette = THEME_PALETTES[theme_name]
        dpg.bind_theme(THEME_TAGS[theme_name])
        dpg.set_value(THEME_AE_COLOR_TAG, palette["ae_line"])
        for tag in self.annotation_tags:
            if dpg.does_item_exist(tag):
                dpg.configure_item(
                    tag, color=palette["plot_legend_bg"]
                )
        for tag in MUTED_TEXT_TAGS:
            if dpg.does_item_exist(tag):
                dpg.configure_item(tag, color=palette["muted_text"])
        if dpg.does_item_exist(STATUS_TAG):
            self._set_status(
                dpg.get_value(STATUS_TAG),
                error=self.status_is_error,
            )

    def _set_status(self, message, error=False):
        """Update the status message text and theme-appropriate color."""
        palette = THEME_PALETTES[self.theme_name]
        color = palette["status_error" if error else "status_success"]
        self.status_is_error = error
        dpg.set_value(STATUS_TAG, message)
        dpg.configure_item(STATUS_TAG, color=color)

    def _clear_plot(self):
        """Remove all plotted series and annotations."""
        for tags in (self.series_tags, self.annotation_tags):
            for tag in tags:
                if dpg.does_item_exist(tag):
                    dpg.delete_item(tag)
            tags.clear()

    def _clear_fractions(self):
        """Remove all rows from the fractions table."""
        for tag in self.fraction_row_tags:
            if dpg.does_item_exist(tag):
                dpg.delete_item(tag)
        self.fraction_row_tags.clear()

    def _update_plot(self, cct_data, ae3_i, ae1_i, rates):
        self._clear_plot()

        x_min = min([1.0] + [1.0 / rate for rate in rates])
        max_x = round_up(ae3_i / min(rates))
        annotation_temp = 30
        annotation_color = THEME_PALETTES[self.theme_name][
            "plot_legend_bg"
        ]

        for label, temperature in (
            (f"Ae3 = {ae3_i} °C", ae3_i),
            (f"Ae1 = {ae1_i} °C", ae1_i),
        ):
            series = dpg.add_line_series(
                [x_min, max_x],
                [temperature, temperature],
                parent=PLOT_Y_AXIS_TAG,
                label="",
            )
            dpg.bind_item_theme(series, "theme_ae")
            self.series_tags.append(series)
            annotation = dpg.add_plot_annotation(
                parent=PLOT_TAG,
                label=label,
                default_value=(x_min, temperature),
                offset=(8, -12),
                color=annotation_color,
            )
            self.annotation_tags.append(annotation)

        temperatures = list(range(ae3_i - 1, -1, -1))
        phase_x = {phase: [] for phase in PHASE_ORDER}
        phase_y = {phase: [] for phase in PHASE_ORDER}

        for rate in rates:
            times = [
                (ae3_i - temperature) / rate
                for temperature in temperatures
            ]
            series = dpg.add_line_series(
                times,
                temperatures,
                parent=PLOT_Y_AXIS_TAG,
                label="",
            )
            dpg.bind_item_theme(series, "theme_cooling")
            self.series_tags.append(series)
            if rate in KEY_RATES:
                annotation = dpg.add_plot_annotation(
                    parent=PLOT_TAG,
                    label=f"{rate:g} °C/s",
                    default_value=(
                        (ae3_i - annotation_temp) / rate,
                        annotation_temp,
                    ),
                    offset=(-85, -14),
                    color=annotation_color,
                )
                self.annotation_tags.append(annotation)

            for phase in PHASE_ORDER:
                for temperature in cct_data[rate][phase]:
                    phase_x[phase].append(
                        (ae3_i - temperature) / rate
                    )
                    phase_y[phase].append(temperature)

        for phase in ["f", "p", "b", "m"]:
            x_values = []
            y_values = []
            for rate in rates:
                points = cct_data[rate][phase]
                if points:
                    x_values.append((ae3_i - points[0]) / rate)
                    y_values.append(points[0])
            if not x_values:
                continue
            series = dpg.add_line_series(
                x_values,
                y_values,
                parent=PLOT_Y_AXIS_TAG,
                label=f"{PHASE_LABELS[phase]} start",
            )
            dpg.bind_item_theme(series, f"theme_{phase}")
            self.series_tags.append(series)

        for phase in PHASE_ORDER:
            if not phase_x[phase]:
                continue
            series = dpg.add_scatter_series(
                phase_x[phase],
                phase_y[phase],
                parent=PLOT_Y_AXIS_TAG,
                label=PHASE_LABELS[phase],
            )
            dpg.bind_item_theme(series, f"theme_{phase}")
            self.series_tags.append(series)

        dpg.set_axis_limits(PLOT_X_AXIS_TAG, x_min, max_x)
        dpg.set_axis_limits(PLOT_Y_AXIS_TAG, 0, ae3_i + 25)

    def _update_fractions(self, fractions_df):
        self._clear_fractions()

        for _, row in fractions_df.iterrows():
            row_tag = dpg.add_table_row(parent=FRACTIONS_TABLE_TAG)
            dpg.add_text(f"{row['Rate']:g}", parent=row_tag)
            for column in FRACTION_COLUMNS:
                dpg.add_text(f"{row[column]:.2f}", parent=row_tag)
            self.fraction_row_tags.append(row_tag)


def main():
    """Launch the Dear PyGui CCT predictor application."""
    dpg.create_context()
    dpg.create_viewport(
        title="Steel CCT Predictor",
        width=1400,
        height=900,
        min_width=1000,
        min_height=720,
    )
    create_themes()
    app = SteelCctApp()
    app.build_ui()
    dpg.setup_dearpygui()
    dpg.show_viewport()
    dpg.set_primary_window("primary_window", True)
    dpg.start_dearpygui()
    dpg.destroy_context()


if __name__ == "__main__":
    main()
