"""Tests for mutation-in-cell configuration handling."""

from omegaconf import OmegaConf

from gcell.cell.mutincell import _load_genome_from_path, _prepare_celltype_config


def _config():
    return OmegaConf.create(
        {
            "s3_file_sys": "caller-s3",
            "celltype": {
                "data_dir": "/data/gbm/",
                "interpret_dir": "/results/gbm/",
                "input": False,
                "jacob": False,
                "embed": True,
                "assets_dir": "/assets/",
                "num_cls": 3,
            },
        }
    )


def test_prepare_celltype_config_preserves_caller_paths_and_settings():
    source = _config()

    cfg = _prepare_celltype_config(source)

    assert cfg.celltype.data_dir == "/data/gbm/"
    assert cfg.celltype.interpret_dir == "/results/gbm/"
    assert cfg.celltype.num_cls == 3
    assert cfg.celltype.assets_dir == "/assets/"
    assert cfg.celltype.embed is True
    assert cfg.s3_file_sys == "caller-s3"
    assert cfg.celltype.input is True
    assert cfg.celltype.jacob is True
    # Preparing a scorer config must not mutate the caller's config object.
    assert source.celltype.input is False
    assert source.celltype.jacob is False


def test_prepare_celltype_config_accepts_yaml_and_explicit_overrides(tmp_path):
    config_path = tmp_path / "interpret.yaml"
    OmegaConf.save(_config(), config_path)

    cfg = _prepare_celltype_config(
        config_path,
        data_dir="/data/idhwt/",
        interpret_dir="/results/idhwt/",
    )

    assert cfg.celltype.data_dir == "/data/idhwt/"
    assert cfg.celltype.interpret_dir == "/results/idhwt/"


def test_load_genome_from_explicit_fasta(tmp_path):
    fasta_path = tmp_path / "custom.fa"
    fasta_path.write_text(">chr8\nAACCGGTT\n")

    genome = _load_genome_from_path("hg38", fasta_path)

    assert genome.chr_suffix == "chr"
    assert genome.get_sequence("chr8", 2, 6).seq == "CCGG"
