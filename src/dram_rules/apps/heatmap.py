from __future__ import annotations

from math import pi
from pathlib import Path

import panel as pn
import param
import polars as pl
from bokeh.embed import file_html
from bokeh.layouts import row
from bokeh.models import Div
from bokeh.palettes import BuGn, Cividis256
from bokeh.plotting import figure
from bokeh.resources import INLINE
from bokeh.transform import factor_cmap, linear_cmap, log_cmap
from panel_material_ui import Tree

from dram_rules.definitions import TAXONOMY_RANKS_REGEX
from dram_rules.heatmaps import Heatmap, View, color_options, frames, heatmaps
from dram_rules.rule_parser.rules import RuleResults

pn.extension("tabulator", "katex", template="bootstrap")

PALETTE_CATEGORICAL = BuGn
PALETTE_CONTINUOUS = Cividis256

HEATMAP_CELL_HEIGHT = 15
HEATMAP_CELL_WIDTH = 15
# Drawn instead when the taxonomy filter leaves no genome.
NO_GENOMES = "No genomes match the selected taxonomy."


def heatmap(
    df: pl.DataFrame,
    y_col,
    tooltip_cols,
    title="",
    rect_kw=None,
    c_min=0,
    c_max=1,
    c_col: str | None = None,
    x_col: str | None = None,
    log_colors: bool = False,
    **fig_kwargs,
):
    """
    Make a heatmap from a dataframe

    Parameters
    ----------
    df : pl.DataFrame
        The dataframe to make the heatmap from
    x_col : str
        The column to use for the x-axis
    y_col : str
        The column to use for the y-axis
    c_col : str
        The column to use for the color
    tooltip_cols : list
        A list of tuples of columns to use for the tooltips
    title : str
        The title of the plot
    rect_kw : dict
        Keyword arguments for the rect
    c_min : float
        The minimum value for the color
    c_max : float
        The maximum value for the color

    Returns
    -------
    Plot
        The heatmap plot
    """

    rect_kw = rect_kw or {}

    tooltips = []
    for col in tooltip_cols:
        if isinstance(col, tuple):
            tooltips.append(col)
        else:
            tooltips.append((col.replace("_", " ").title(), f"@{col}"))

    p = figure(
        frame_width=HEATMAP_CELL_WIDTH * df[x_col].n_unique(),
        frame_height=HEATMAP_CELL_WIDTH * df[y_col].n_unique(),
        x_range=df[x_col].unique(maintain_order=True).to_list(),
        y_range=df[y_col].unique(maintain_order=True).to_list(),
        tools="hover",
        toolbar_location=None,
        tooltips=tooltips,
        # title="\n".join(char for char in title),
        title=title,
        title_location="right",
        **fig_kwargs,
    )

    color_dtype = df.schema[c_col]
    if color_dtype.is_numeric():
        palette = tuple(reversed(PALETTE_CONTINUOUS))
        if log_colors:
            fill_color = log_cmap(c_col, palette=palette, low=c_min, high=c_max)
        else:
            fill_color = linear_cmap(c_col, palette=palette, low=c_min, high=c_max)
    else:
        df = df.with_columns(pl.col(c_col).cast(pl.String))
        factors = (
            ["false", "true"]
            if color_dtype == pl.Boolean
            else df[c_col].drop_nulls().unique().sort().to_list()
        )
        max_factors = max(PALETTE_CATEGORICAL.keys())
        palette = (
            PALETTE_CATEGORICAL[max(len(factors), 3)]
            if len(factors) <= max_factors
            else PALETTE_CONTINUOUS
        )
        fill_color = factor_cmap(
            c_col, palette=tuple(reversed(palette)), factors=factors
        )
    p.rect(
        x=x_col,
        y=y_col,
        width=0.9,
        height=0.9,
        source=df,
        fill_alpha=0.9,
        color=fill_color,
        **rect_kw,
    )

    p.title.text_font_size = "8pt"

    p.grid.grid_line_color = None
    p.axis.axis_line_color = None
    p.axis.major_tick_line_color = None
    p.axis.major_label_text_font_size = "12px"
    p.xaxis.major_label_orientation = pi / 2

    return p


def figures(maps: list[Heatmap]) -> list:
    """Bokeh figures of `maps`, side by side: only the first shows its y axis."""
    return [
        heatmap(
            h.df,
            x_col=h.x,
            y_col=h.y,
            c_col=h.color,
            tooltip_cols=h.tooltips,
            title=h.title,
            c_max=h.c_max,
            **({"y_axis_location": None} if i else {}),
        )
        for i, h in enumerate(maps)
    ]


def heatmap_path(output_dir: Path, level: str, color: str) -> Path:
    """Where the heatmap of `level` coloured by `color` is saved."""
    return output_dir / f"heatmap_{level}_{color.replace('/', '_')}.html"


def save_html(models: list, path: Path, title: str) -> None:
    """Write Bokeh `models`, in a row, as one offline HTML file."""
    path.write_text(
        file_html(row(*models), INLINE, title=title, _always_new=True),
        encoding="utf-8",
    )


def write_heatmaps(
    dfs: dict[str, RuleResults],
    meta: pl.DataFrame | None,
    output_dir: Path,
    title: str,
) -> None:
    """Save every heatmap of a sheet, unfiltered: one file per Evaluation Level
    and colour."""
    for level, colors in color_options(dfs).items():
        for color in colors:
            maps = heatmaps(dfs, meta, View(level, color))
            models = figures(maps) or [Div(text=NO_GENOMES)]
            save_html(models, heatmap_path(output_dir, level, color), title)


class Dashboard(pn.viewable.Viewer):
    """
    A class representing a dashboard for visualizing data.

    Parameters:
    -----------
    module_df : pl.DataFrame
        The module dataframe.
    etc_df : pl.DataFrame
        The etc dataframe.
    function_df : pl.DataFrame
        The function dataframe.
    tax_tree_data : optional
        The taxonomy tree data.
    """

    min_coverage = param.Number(default=0, bounds=(0, 1), label="Minimum Coverage")
    view = param.ClassSelector(class_=pn.template.FastListTemplate)
    plot_view = param.ClassSelector(class_=pn.Row)

    def __init__(
        self,
        dfs: dict[str, RuleResults],
        meta: pl.DataFrame | None = None,
        taxanomy_tree_data: list[dict] | None = None,
        selected_tax_tree: list[str] | None = None,
        output_dir: str | Path | None = None,
        title: str = "DRAM Product Visualization",
    ):
        super().__init__()
        self.dfs = dfs
        # Completeness and Contamination per genome, drawn before the Groups.
        self.meta = meta
        self.title = title
        self.taxonomy_tree_data = taxanomy_tree_data
        self._output_dir = Path(output_dir) if output_dir else None
        self.plot_view = pn.Row()
        self.download_button = pn.widgets.Button(
            label="Download Heatmap", color="primary"
        )
        self.download_button.on_click(self.download_heatmap)

        self.redraw_button = pn.widgets.Button(label="Redraw", color="primary")
        self.reset_button = pn.widgets.Button(label="Reset Filters", color="warning")
        self.reset_button.on_click(self.reset_filters)

        self.redraw_button.on_click(self.update_plot)

        self.tax_axis_filter = pn.widgets.Checkbox(
            label="Show Taxonomy on Y Axis", value=False
        )
        self.tax_axis_rank = pn.widgets.Select(
            label="Taxonomy Label",
            options=list(TAXONOMY_RANKS_REGEX),
            visible=False,
            value="genus",
        )
        self.show_tax_box = pn.Column(self.tax_axis_filter, self.tax_axis_rank)
        pn.bind(self.reveal_tax_axis_rank_selector, self.tax_axis_filter, watch=True)

        self.taxonomy_filter = None
        self._taxonomy_paths = {}
        if self.taxonomy_tree_data is not None:

            def index_items(items, parent_path=()):
                for index, item in enumerate(items):
                    path = (*parent_path, index)
                    self._taxonomy_paths[item["id"]] = path
                    index_items(item.get("items", []), path)

            index_items(self.taxonomy_tree_data)
            self.taxonomy_filter = Tree(
                items=self.taxonomy_tree_data,
                checkboxes=True,
                multi_select=True,
                propagate_to_child=True,
                propagate_to_parent=True,
                expanded=[],
            )
            self.taxonomy_filter.active = (
                list(self._taxonomy_paths.values())
                if selected_tax_tree is None
                else [
                    self._taxonomy_paths[node_id]
                    for node_id in selected_tax_tree
                    if node_id in self._taxonomy_paths
                ]
            )

        self.column_options = pn.widgets.NestedSelect(
            label="Y and C columns",
            options=color_options(self.dfs),
            levels=["Y Column", "Color Column"],
        )

        self._init_view()

    def __panel__(self, *args, **kwargs):
        return self.view

    def _init_view(self):
        additional_sidebar = []
        self.update_plot()

        if self.taxonomy_tree_data is not None:
            additional_sidebar.append(self.show_tax_box)
            additional_sidebar.append("## Taxonomy Filter (genome heatmaps)")
            additional_sidebar.append(self.taxonomy_filter)

        self.view = pn.template.FastListTemplate(
            title=self.title,
            # main=[self.plot_view],
            main=[
                pn.Tabs(
                    ("Heatmap", self.plot_view),
                    *[
                        (
                            f"{group} df",
                            pn.widgets.Tabulator(df.to_pandas(), page_size=50),
                        )
                        for group, df, _, _ in frames(self.dfs, self.meta, self.y_col)
                    ],
                )
            ],
            sidebar=[
                pn.Row(self.redraw_button, self.reset_button),
                self.download_button,
                pn.Row(self.column_options),
                self.param.min_coverage,
                *additional_sidebar,
            ],
        )

    @property
    def y_col(self):
        return self.column_options.value["Y Column"]

    @property
    def color_col(self):
        return self.column_options.value["Color Column"]

    def current_view(self) -> View:
        """The heatmaps the widgets ask for."""
        taxa = None
        if self.taxonomy_filter is not None:
            # Node ids are whole lineages, so a genome shows when the node of its
            # own lineage is selected (a selected ancestor alone doesn't match).
            taxa = [n["id"].replace("; ", ";") for n in self.taxonomy_filter.value]
        return View(
            self.y_col,
            self.color_col,
            self.min_coverage,
            taxa,
            self.tax_axis_rank.value if self.tax_axis_filter.value else None,
        )

    def update_plot(self, event=None):
        """Draw the heatmaps of the current view."""
        maps = heatmaps(self.dfs, self.meta, self.current_view())
        self.plot_view[:] = figures(maps) or [pn.pane.Markdown(NO_GENOMES)]

    def reset_filters(self, event=None):
        """
        Resets the filters applied to the heatmap.

        Parameters:
        - event (optional): The event that triggered the reset. Defaults to None.
        """

        self.min_coverage = self.param.min_coverage.default

        if self.taxonomy_filter is not None:
            self.taxonomy_filter.active = list(self._taxonomy_paths.values())
            self.tax_axis_filter.value = False
            self.tax_axis_rank.visible = False
            self.tax_axis_rank.value = "genus"

    def reveal_tax_axis_rank_selector(
        self, event=None, tax_axis_filter_value: bool | None = None
    ):
        """
        Set the taxonomy filter
        """
        if isinstance(tax_axis_filter_value, bool) and tax_axis_filter_value:
            self.tax_axis_filter.value = tax_axis_filter_value
        if self.tax_axis_filter.value:
            self.tax_axis_rank.visible = True
            return
        self.tax_axis_rank.visible = False

    def download_heatmap(self, event=None, output_dir=None):
        """Save the heatmaps on screen as HTML."""
        output_dir = output_dir or self._output_dir or Path.cwd()
        path = heatmap_path(output_dir, self.y_col, self.color_col)
        models = [
            Div(text=pane.object) if isinstance(pane, pn.pane.Markdown) else pane.object
            for pane in self.plot_view
        ]
        save_html(models, path, self.title)
