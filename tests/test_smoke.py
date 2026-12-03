def test_imports_and_config():
    import highdicom  # noqa: F401
    import idc_index  # noqa: F401
    import pydicom  # noqa: F401

    from src import config

    assert config.RANDOM_SEED == 2026
    assert config.MIN_VOLUME_ML == 1.0
    assert config.SENSITIVITY_VOLUMES_ML == [0.0, 0.5, 3.0]
