# -*- coding: utf-8 -*-

import pytest

from phuego.params import (
    check_damping,
    check_support_folder,
    parse_fisher_geneset,
    parse_kde_cutoff,
    resolve_layer_path,
    translate_kde_field,
)
from phuego.load_seeds import layer_classification


class TestKdeCutoff:
    def test_default_optimal(self):
        assert parse_kde_cutoff("optimal") == ["optimal"]

    def test_list_range_and_optimal_are_sorted_and_deduplicated(self):
        assert parse_kde_cutoff("0.9, optimal,0.7,0.7-0.72") == ["optimal", 0.7, 0.71, 0.72, 0.9]

    def test_range_includes_both_ends(self):
        assert translate_kde_field("0.82-0.95") == pytest.approx([0.82 + 0.01 * i for i in range(14)])

    def test_adjacent_range(self):
        assert parse_kde_cutoff("0.82-0.83") == [0.82, 0.83]

    @pytest.mark.parametrize("value", ["0.4", "0.96", "0.3-0.6", "0.9-0.8", "0.7-0.7", "abc", "0.5-0.6-0.7"])
    def test_invalid_values_exit(self, value):
        with pytest.raises(SystemExit):
            parse_kde_cutoff(value)

    def test_legacy_literal_is_accepted_with_warning(self, capsys):
        with pytest.warns(FutureWarning):
            assert parse_kde_cutoff("[0.5, 0.85]") == [0.5, 0.85]
        assert "deprecated" in capsys.readouterr().err

    def test_python_api_values(self):
        assert parse_kde_cutoff(0.85) == [0.85]
        assert parse_kde_cutoff([0.85, 0.5]) == [0.5, 0.85]


class TestFisherGeneset:
    def test_comma_list(self):
        assert parse_fisher_geneset("P,RT,K") == ["P", "RT", "K"]

    def test_new_codes(self):
        assert parse_fisher_geneset("KDi,KDr,Dc") == ["KDi", "KDr", "Dc"]

    def test_legacy_literal(self):
        with pytest.warns(FutureWarning):
            assert parse_fisher_geneset("['C','F']") == ["C", "F"]

    def test_unknown_code_exits(self):
        with pytest.raises(SystemExit):
            parse_fisher_geneset("K,X")


class TestDamping:
    def test_default_is_silent(self, capsys):
        check_damping("damping_seed", 0.85)
        assert capsys.readouterr().err == ""

    def test_outside_recommended_range_warns_but_runs(self, capsys):
        check_damping("damping_seed", 0.99)
        assert "outside the recommended range" in capsys.readouterr().err

    @pytest.mark.parametrize("value", [0, 1, 1.5, -0.2])
    def test_invalid_exits(self, value):
        with pytest.raises(SystemExit):
            check_damping("damping_seed", value)


class TestLayers:
    def test_named_divisions(self):
        assert resolve_layer_path("phos", "/s/") == "/s/pfam_domains.txt"
        assert resolve_layer_path("sc", "/s/") == "/s/receptor_tf.txt"

    def test_one_needs_no_file(self):
        assert resolve_layer_path("one", "/s/") is None
        assert layer_classification(None) == ("", [], "", [])

    def test_unknown_division_exits(self):
        with pytest.raises(SystemExit):
            resolve_layer_path("phospho", "/s/")

    def test_custom_requires_existing_file(self, tmp_path):
        with pytest.raises(SystemExit):
            resolve_layer_path("custom", "/s/", "")
        with pytest.raises(SystemExit):
            resolve_layer_path("custom", "/s/", str(tmp_path / "missing.txt"))
        layer_file = tmp_path / "layers.txt"
        layer_file.write_text("receptor_layer\tA\tB\ntf_layer\tC\n")
        assert resolve_layer_path("custom", "/s/", str(layer_file)) == str(layer_file)
        assert layer_classification(str(layer_file)) == ("receptor_layer", ["A", "B"], "tf_layer", ["C"])

    def test_one_and_two_layer_files(self, tmp_path):
        empty = tmp_path / "empty.txt"
        empty.write_text("")
        assert layer_classification(str(empty)) == ("", [], "", [])
        one = tmp_path / "one.txt"
        one.write_text("kinases\tA\tB\n")
        assert layer_classification(str(one)) == ("kinases", ["A", "B"], "", [])


class TestSupportFolder:
    def test_complete_folder_passes(self, support):
        folder = str(support) + "/"
        check_support_folder(folder, "gic", folder + "pfam_domains.txt", folder + "intact/", ["K"])

    def test_missing_semsim_lists_available_types(self, support, capsys):
        folder = str(support) + "/"
        with pytest.raises(SystemExit) as error:
            check_support_folder(folder, "resnikbma", None, folder + "intact/", ["K"])
        message = str(error.value)
        assert "resnikbma_mean_std.txt" in message
        assert "available in this folder: gic" in message

    def test_missing_geneset(self, support):
        folder = str(support) + "/"
        with pytest.raises(SystemExit) as error:
            check_support_folder(folder, "gic", None, folder + "intact/", ["B"])
        assert "intact/B.txt" in str(error.value)
