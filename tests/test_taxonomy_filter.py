import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import panel as pn
import polars as pl
from bokeh.document import Document
from panel.io.state import set_curdoc
from panel_material_ui import Tree

from dram_rules.apps.heatmap import Dashboard
from dram_rules.processing.process_annotations import (
    build_tax_edge_df_pl,
    build_tree_pl,
)
from dram_rules.rule_parser.rules import RuleResults


def results(groups: dict[str, pl.DataFrame]) -> RuleResults:
    """`groups` as `evaluate` would return them, naming the columns they have."""
    values = {
        g: "coverage_percentage" if "coverage_percentage" in df.columns else "present"
        for g, df in groups.items()
    }
    columns = {c for df in groups.values() for c in df.columns}
    abundance = next(
        (c for c in ("sample_abundance", "mean_sample_abundance") if c in columns),
        None,
    )
    return RuleResults(groups, values, abundance)


def node_ids(nodes):
    """Every node id in a taxonomy tree, depth first."""
    for node in nodes:
        yield node["id"]
        yield from node_ids(node["items"])


class TaxonomyFilterTests(unittest.TestCase):
    def setUp(self):
        self.output = tempfile.TemporaryDirectory()
        self.addCleanup(self.output.cleanup)
        self.output_dir = Path(self.output.name)
        self.taxonomies = [
            "d__Bacteria;p__A;c__A;o__A;f__A;g__A;s__one",
            "d__Bacteria;p__A;c__A;o__A;f__A;g__A;s__two",
            "d__Bacteria;p__B;c__B;o__B;f__B;g__B;s__three",
        ]
        self.frame = pl.DataFrame(
            {
                "genome": ["g1", "g2", "g3", "g4"],
                "taxonomy": [
                    self.taxonomies[0],
                    self.taxonomies[0],
                    self.taxonomies[1],
                    self.taxonomies[2],
                ],
                "name": ["Trait"] * 4,
                "present": [True, False, True, True],
                "mean_sample_abundance": [1.0, 2.0, 3.0, 4.0],
            }
        )
        edges, _ = build_tax_edge_df_pl(self.frame.select("genome", "taxonomy"))
        self.tree = build_tree_pl(
            edges, id_cb=lambda source, child, parent_id: f"{parent_id};{child}"
        )
        self.dfs = {
            "genome": {
                "All": self.frame,
                "Second": self.frame.filter(pl.col("genome") == "g4"),
            },
            "sample": {
                "All": pl.DataFrame(
                    {
                        "sample": ["sample1"],
                        "name": ["Trait"],
                        "present": [True],
                        "sample_abundance": [10.0],
                    }
                )
            },
        }

    def dashboard(self, **kwargs):
        return Dashboard(
            dfs={level: results(groups) for level, groups in self.dfs.items()},
            taxanomy_tree_data=self.tree,
            output_dir=self.output_dir,
            **kwargs,
        )

    def plotted_genomes(self, dashboard):
        return [
            list(pane.object.renderers[0].data_source.data["genome"])
            for pane in dashboard.plot_view
        ]

    def test_node_schema_and_lineage_ids(self):
        def check(nodes):
            for node in nodes:
                self.assertEqual(set(node), {"id", "label", "items"})
                self.assertEqual(node["label"], node["id"].split(";")[-1])
                check(node["items"])

        check(self.tree)
        ids = list(node_ids(self.tree))
        self.assertEqual(len(ids), len(set(ids)))
        self.assertTrue(set(self.taxonomies).issubset(ids))

    def tree_ids(self, taxonomies):
        frame = pl.DataFrame(
            {
                "genome": [f"g{i}" for i in range(len(taxonomies))],
                "taxonomy": taxonomies,
            },
            schema={"genome": pl.String, "taxonomy": pl.String},
        )
        edges, _ = build_tax_edge_df_pl(frame)
        tree = build_tree_pl(
            edges, id_cb=lambda source, child, parent_id: f"{parent_id};{child}"
        )

        return set(node_ids(tree))

    def test_partial_and_missing_lineages_build_a_tree(self):
        ids = self.tree_ids(["d__Bacteria;p__A;c__A", "Unclassified Bacteria", None])
        self.assertEqual(
            ids,
            {
                "d__Bacteria",
                "d__Bacteria;p__A",
                "d__Bacteria;p__A;c__A",
                "Unclassified Bacteria",
            },
        )

    def test_shared_empty_rank_keeps_children_under_their_own_lineage(self):
        ids = self.tree_ids(
            [
                "d__B;p__A;c__A;o__A;f__;g__;s__",
                "d__B;p__B;c__B;o__B;f__;g__X;s__",
            ]
        )
        self.assertIn("d__B;p__B;c__B;o__B;f__;g__X;s__", ids)
        self.assertNotIn("d__B;p__A;c__A;o__A;f__;g__X", ids)

    def test_genomes_without_full_lineage_are_plotted(self):
        frame = pl.DataFrame(
            {
                "genome": ["full", "partial", "none"],
                "taxonomy": [self.taxonomies[0], "d__Bacteria;p__C", None],
                "name": ["Trait"] * 3,
                "present": [True] * 3,
            }
        )
        edges, _ = build_tax_edge_df_pl(frame.select("genome", "taxonomy"))
        tree = build_tree_pl(
            edges, id_cb=lambda source, child, parent_id: f"{parent_id};{child}"
        )
        dashboard = Dashboard(
            dfs={"genome": results({"All": frame})},
            taxanomy_tree_data=tree,
            output_dir=self.output_dir,
        )
        self.assertEqual(self.plotted_genomes(dashboard), [["full", "none", "partial"]])

        dashboard.taxonomy_filter.active = [
            path
            for node_id, path in dashboard._taxonomy_paths.items()
            if node_id != "d__Bacteria;p__C"
        ]
        dashboard.update_plot()
        self.assertEqual(self.plotted_genomes(dashboard), [["full", "none"]])

    def test_genome_whose_lineage_prefixes_another_is_plotted(self):
        frame = pl.DataFrame(
            {
                "genome": ["short", "long"],
                "taxonomy": ["d__B;p__C", "d__B;p__C;c__X"],
                "name": ["Trait"] * 2,
                "present": [True] * 2,
            }
        )
        edges, _ = build_tax_edge_df_pl(frame.select("genome", "taxonomy"))
        tree = build_tree_pl(
            edges, id_cb=lambda source, child, parent_id: f"{parent_id};{child}"
        )
        dashboard = Dashboard(
            dfs={"genome": results({"All": frame})},
            taxanomy_tree_data=tree,
            output_dir=self.output_dir,
        )
        self.assertEqual(self.plotted_genomes(dashboard), [["long", "short"]])

        dashboard.taxonomy_filter.active = [
            path
            for node_id, path in dashboard._taxonomy_paths.items()
            if node_id != "d__B;p__C;c__X"
        ]
        dashboard.update_plot()
        self.assertEqual(self.plotted_genomes(dashboard), [["short"]])

    def test_taxonomy_label_on_y_axis(self):
        frame = self.frame.vstack(
            pl.DataFrame(
                {
                    "genome": ["g5", "g6"],
                    "taxonomy": [
                        "d__Bacteria;p__C",
                        "d__Bacteria;p__C;c__D;o__E;f__F;g__;s__",
                    ],
                    "name": ["Trait", "Trait"],
                    "present": [True, True],
                    "mean_sample_abundance": [5.0, 6.0],
                }
            )
        )
        self.dfs["genome"] = {"All": frame}
        edges, _ = build_tax_edge_df_pl(frame.select("genome", "taxonomy"))
        self.tree = build_tree_pl(
            edges, id_cb=lambda source, child, parent_id: f"{parent_id};{child}"
        )
        dashboard = self.dashboard()

        def y_labels():
            return list(dashboard.plot_view[0].object.y_range.factors)

        dashboard.tax_axis_filter.value = True
        dashboard.tax_axis_rank.value = "genus"
        dashboard.update_plot()
        # g1 and g2 share a genus but keep their own rows; g5 has no genus,
        # and g6's genus is empty ("g__").
        self.assertEqual(
            y_labels(),
            ["g__A | g1", "g__A | g2", "g__A | g3", "g__B | g4", "g5", "g6"],
        )

        dashboard.tax_axis_rank.value = "phylum"
        dashboard.update_plot()
        self.assertEqual(
            y_labels(),
            [
                "p__A | g1",
                "p__A | g2",
                "p__A | g3",
                "p__B | g4",
                "p__C | g5",
                "p__C | g6",
            ],
        )

        dashboard.tax_axis_filter.value = False
        dashboard.update_plot()
        self.assertEqual(y_labels(), ["g1", "g2", "g3", "g4", "g5", "g6"])

    def test_initial_selection(self):
        dashboard = self.dashboard()
        self.assertIsInstance(dashboard.taxonomy_filter, Tree)
        self.assertEqual(
            {item["id"] for item in dashboard.taxonomy_filter.value},
            set(node_ids(self.tree)),
        )
        self.assertEqual(dashboard.taxonomy_filter.expanded, [])
        self.assertTrue(dashboard.taxonomy_filter.checkboxes)
        self.assertTrue(dashboard.taxonomy_filter.propagate_to_child)
        self.assertTrue(dashboard.taxonomy_filter.propagate_to_parent)
        self.assertEqual(
            self.plotted_genomes(dashboard), [["g1", "g2", "g3", "g4"], ["g4"]]
        )

    def test_explicit_empty_and_partial_initial_selection(self):
        empty = self.dashboard(selected_tax_tree=[])
        self.assertEqual(empty.taxonomy_filter.value, [])
        self.assertIsInstance(empty.plot_view[0], pn.pane.Markdown)
        self.assertEqual(
            empty.plot_view[0].object, "No genomes match the selected taxonomy."
        )
        partial = self.dashboard(selected_tax_tree=[self.taxonomies[0]])
        self.assertEqual(self.plotted_genomes(partial), [["g1", "g2"]])

    def test_unchecked_leaf_is_not_restored_by_selected_parent(self):
        dashboard = self.dashboard()
        dashboard.taxonomy_filter.active = [
            path
            for node_id, path in dashboard._taxonomy_paths.items()
            if node_id != self.taxonomies[0]
        ]
        self.assertEqual(self.plotted_genomes(dashboard)[0], ["g1", "g2", "g3", "g4"])
        dashboard.update_plot()
        self.assertEqual(self.plotted_genomes(dashboard), [["g3", "g4"], ["g4"]])
        self.assertTrue(self.dfs["genome"]["All"].equals(self.frame))

    def test_branch_exclusion_skips_empty_groups(self):
        dashboard = self.dashboard()
        branch = "d__Bacteria;p__B"
        dashboard.taxonomy_filter.active = [
            path
            for node_id, path in dashboard._taxonomy_paths.items()
            if node_id != branch and not node_id.startswith(branch + ";")
        ]
        dashboard.update_plot()
        self.assertEqual(self.plotted_genomes(dashboard), [["g1", "g2", "g3"]])
        dashboard.taxonomy_filter.active = [
            dashboard._taxonomy_paths[self.taxonomies[2]]
        ]
        dashboard.update_plot()
        self.assertEqual(self.plotted_genomes(dashboard), [["g4"], ["g4"]])

    def test_reset_requires_redraw_and_restores_defaults(self):
        dashboard = self.dashboard()
        dashboard.taxonomy_filter.active = []
        dashboard.update_plot()
        dashboard.min_coverage = 0.5
        dashboard.tax_axis_filter.value = True
        dashboard.tax_axis_rank.value = "species"
        dashboard.reset_filters()
        self.assertEqual(dashboard.min_coverage, 0)
        self.assertFalse(dashboard.tax_axis_filter.value)
        self.assertFalse(dashboard.tax_axis_rank.visible)
        self.assertEqual(dashboard.tax_axis_rank.value, "genus")
        self.assertEqual(
            len(dashboard.taxonomy_filter.active), len(dashboard._taxonomy_paths)
        )
        self.assertIsInstance(dashboard.plot_view[0], pn.pane.Markdown)
        dashboard.update_plot()
        self.assertEqual(self.plotted_genomes(dashboard)[0], ["g1", "g2", "g3", "g4"])

    def test_first_nonempty_group_keeps_y_axis(self):
        self.dfs["genome"]["All"] = self.frame.filter(pl.col("genome") == "g1")
        dashboard = self.dashboard(selected_tax_tree=[self.taxonomies[2]])
        self.assertEqual(self.plotted_genomes(dashboard), [["g4"]])
        self.assertTrue(dashboard.plot_view[0].object.yaxis)

    def test_lineage_whitespace_normalization(self):
        edges, _ = build_tax_edge_df_pl(self.frame.select("genome", "taxonomy"))
        self.tree = build_tree_pl(
            edges, id_cb=lambda source, child, parent_id: f"{parent_id}; {child}"
        )
        dashboard = self.dashboard()
        self.assertEqual(self.plotted_genomes(dashboard)[0], ["g1", "g2", "g3", "g4"])

    def test_sample_mode_ignores_taxonomy_selection(self):
        dashboard = self.dashboard(selected_tax_tree=[])
        dashboard.column_options.value = {
            "Y Column": "sample",
            "Color Column": "sample_abundance",
        }
        dashboard.tax_axis_filter.value = True
        dashboard.update_plot()
        source = dashboard.plot_view[0].object.renderers[0].data_source.data
        self.assertEqual(list(source["sample"]), ["sample1"])
        self.assertEqual(list(source["sample_abundance"]), [10.0])
        with_taxonomy = self.frame
        self.assertIs(dashboard.filter_by_taxonomy(with_taxonomy), with_taxonomy)

    def test_without_taxonomy(self):
        frame = self.frame.drop("taxonomy")
        dashboard = Dashboard(
            dfs={"genome": results({"All": frame})}, output_dir=self.output_dir
        )
        self.assertIsNone(dashboard.taxonomy_filter)
        self.assertEqual(self.plotted_genomes(dashboard)[0], ["g1", "g2", "g3", "g4"])
        with_tree = self.dashboard(selected_tax_tree=[])
        self.assertIs(with_tree.filter_by_taxonomy(frame), frame)

    def test_html_export_and_restoring_selection(self):
        dashboard = self.dashboard(selected_tax_tree=[self.taxonomies[0]])
        exported = self.output_dir / "heatmap_genome_presence_coverage.html"
        html = exported.read_text()
        self.assertIn('"g1"', html)
        self.assertNotIn('"g3"', html)
        dashboard.taxonomy_filter.active = []
        dashboard.update_plot()
        dashboard.download_heatmap()
        self.assertIn("No genomes match the selected taxonomy.", exported.read_text())
        dashboard.taxonomy_filter.active = [
            dashboard._taxonomy_paths[self.taxonomies[2]]
        ]
        dashboard.redraw_button.clicks += 1
        dashboard.download_heatmap()
        self.assertEqual(self.plotted_genomes(dashboard), [["g4"], ["g4"]])
        self.assertIn('"g4"', exported.read_text())

    def test_html_export_preserves_live_document(self):
        document = Document()
        with set_curdoc(document):
            dashboard = self.dashboard()
            dashboard.plot_view.server_doc(document, location=False)
            dashboard.download_heatmap()
            dashboard.taxonomy_filter.active = []
            dashboard.update_plot()
            dashboard.download_heatmap()
            dashboard.reset_filters()
            dashboard.update_plot()
            dashboard.download_heatmap()
            self.assertEqual(
                self.plotted_genomes(dashboard)[0], ["g1", "g2", "g3", "g4"]
            )
            self.assertTrue(document.roots)
            self.assertTrue(
                all(model.document is document for model in document.models)
            )

    def test_redraw_and_export_do_not_convert_to_pandas(self):
        dashboard = self.dashboard()
        with patch.object(
            pl.DataFrame, "to_pandas", side_effect=AssertionError("pandas conversion")
        ):
            dashboard.taxonomy_filter.active = [
                dashboard._taxonomy_paths[self.taxonomies[0]]
            ]
            dashboard.update_plot()
            dashboard.download_heatmap()
            self.assertEqual(self.plotted_genomes(dashboard), [["g1", "g2"]])
            dashboard.column_options.value = {
                "Y Column": "sample",
                "Color Column": "sample_abundance",
            }
            dashboard.update_plot()
            dashboard.download_heatmap()
            dashboard.column_options.value = {
                "Y Column": "genome",
                "Color Column": "mean_sample_abundance",
            }
            dashboard.update_plot()
            dashboard.download_heatmap()

    def test_coverage_threshold_and_stable_sort(self):
        self.dfs["genome"]["All"] = self.frame.drop("present").with_columns(
            pl.Series("coverage_percentage", [0.1, 0.5, None, 1.0])
        )
        dashboard = self.dashboard()
        dashboard.min_coverage = 0.5
        dashboard.update_plot()
        values = (
            dashboard.plot_view[0]
            .object.renderers[0]
            .data_source.data["coverage_percentage"]
        )
        self.assertEqual(list(values[:2]), [0.0, 0.5])
        self.assertEqual(values[3], 1.0)
        self.assertEqual(
            self.dfs["genome"]["All"]["coverage_percentage"].to_list(),
            [0.1, 0.5, None, 1.0],
        )
        unsorted = pl.DataFrame({"genome": ["b", "a", "a", None], "row": [0, 1, 2, 3]})
        self.assertEqual(dashboard.sort_rows(unsorted)["row"].to_list(), [1, 2, 0, 3])


if __name__ == "__main__":
    unittest.main()
