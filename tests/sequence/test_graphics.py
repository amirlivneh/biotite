from pathlib import Path
import pytest
import biotite.sequence as seq
import biotite.structure.alphabet as struc_alph


@pytest.mark.parametrize(
    "scheme_path",
    sorted((Path(seq.__file__).parent / "graphics" / "color_schemes").glob("*.json")),
    ids=lambda path: path.name,
)
def test_load(scheme_path):
    pytest.importorskip("matplotlib")
    from matplotlib.colors import to_rgb
    import biotite.sequence.graphics as graphics

    supported_alphabets = [
        seq.NucleotideSequence.alphabet_ambiguous,
        seq.ProteinSequence.alphabet_ambiguous,
        struc_alph.I3DSequence.alphabet,
        struc_alph.ProteinBlocksSequence.alphabet,
    ]

    test_scheme = graphics.ColorScheme.load(scheme_path)

    assert isinstance(test_scheme, graphics.ColorScheme)
    assert test_scheme.alphabet in supported_alphabets
    assert len(test_scheme.colors) == len(test_scheme.alphabet)
    for color in test_scheme.colors:
        if color is not None:
            # Should not raise error
            to_rgb(color)
    # The fitted scheme replaces undefined colors by the default
    fitted = test_scheme.fit(test_scheme.alphabet, default="black")
    assert len(fitted) == len(test_scheme.alphabet)
    assert None not in fitted


def test_color_scheme_fit():
    """
    Fitting a scheme to a smaller alphabet gives the colors of the
    respective symbols, while an incompatible alphabet is rejected.
    """
    pytest.importorskip("matplotlib")
    import biotite.sequence.graphics as graphics

    alphabet = seq.NucleotideSequence.alphabet_ambiguous
    scheme = graphics.ColorScheme(
        "test", alphabet, [f"C{i}" for i in range(len(alphabet))]
    )
    unamb_alphabet = seq.NucleotideSequence.alphabet_unambiguous
    assert scheme.fit(unamb_alphabet) == ["C0", "C1", "C2", "C3"]
    assert scheme.fit(alphabet) == scheme.colors
    with pytest.raises(ValueError):
        scheme.fit(seq.ProteinSequence.alphabet_ambiguous)
    with pytest.raises(ValueError):
        graphics.ColorScheme("test", alphabet, ["C0"])


def test_feature_map_location_range():
    """
    A feature outside the plotted location range is not drawn, and a feature
    that crosses the end of the range stops there.
    """
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt
    import biotite.sequence.graphics as graphics

    loc_range = (1, 11)
    annotation = seq.Annotation(
        [
            seq.Feature("misc_feature", [seq.Location(8, 20)]),
            seq.Feature("misc_feature", [seq.Location(30, 40)]),
        ]
    )
    _, axes = plt.subplots()

    graphics.plot_feature_map(axes, annotation, loc_range=loc_range)

    line_length = loc_range[1] - loc_range[0]
    for patch in axes.patches:
        assert patch.get_x() + patch.get_width() <= line_length
