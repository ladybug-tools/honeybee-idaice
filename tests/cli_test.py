from click.testing import CliRunner
import os
import pathlib
import shutil

from honeybee_idaice.archive import unzip_idm_to_folder
from honeybee_idaice.cli.translate import model_to_idm_cli


def test_model_to_idm():
    runner = CliRunner()
    input_hb_model = './tests/assets/revit_sample_model_wall_finish.hbjson'
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    out_file = 'cli_test.idm'

    in_args = [
        input_hb_model, '--name', out_file, '--wall-thickness', 0.35,
        '--folder', out_folder.as_posix()
    ]
    result = runner.invoke(model_to_idm_cli, in_args)
    assert result.exit_code == 0

    out_path = os.path.join(out_folder.as_posix(), out_file)
    assert os.path.isfile(out_path)
    os.remove(out_path)


def test_model_to_idm_version():
    runner = CliRunner()
    input_hb_model = './tests/assets/single-room.hbjson'
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    out_path = out_folder.joinpath('cli_version_test.idm')

    in_args = [
        input_hb_model, '--ida-ice-version', '5.1',
        '--output-file', out_path.as_posix()
    ]
    result = runner.invoke(model_to_idm_cli, in_args)
    assert result.exit_code == 0
    assert out_path.is_file()

    extract_dir = out_folder.joinpath('cli_version_test_extracted')
    if extract_dir.exists():
        shutil.rmtree(extract_dir)
    extract_dir.mkdir(parents=True, exist_ok=True)
    unzip_idm_to_folder(out_path, extract_dir)

    bldg_lines = extract_dir.joinpath('cli_version_test.idm').read_text(
        encoding='utf-8-sig'
    ).splitlines()
    assert bldg_lines[0] == ';IDA 5.1 Data UTF-8'
    assert '(ICE :VER 5.1)' in bldg_lines[1]

    room_lines = extract_dir.joinpath(
        'cli_version_test', 'Wände 木.idm'
    ).read_text(encoding='utf-8-sig').splitlines()
    assert room_lines[0] == ';IDA 5.1 Data UTF-8'
    assert '(ICE :VER 5.1)' in room_lines[1]

    os.remove(out_path)
    shutil.rmtree(extract_dir)
