import hashlib
import pathlib
import pytest
from ladybug.location import Location
from ladybug.projectinfo import ProjectInfo
from honeybee.model import Model
from honeybee_idaice.archive import unzip_idm_to_folder
from honeybee_idaice.config import folders
from honeybee_idaice.template import parse_idm_blocks, get_expr_info
from honeybee_idaice.writer import model_to_idm


def test_model():
    in_file = './tests/assets/revit_sample_model_wall_finish.hbjson'
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    model = Model.from_hbjson(in_file)
    outf = model_to_idm(model, out_folder.as_posix(), name='revit_sample_model')
    assert outf.exists()


def test_non_ascii():
    in_file = './tests/assets/single-room.hbjson'
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    model = Model.from_hbjson(in_file)
    outf = model_to_idm(model, out_folder.as_posix(), name='single-room', debug=True)
    assert outf.is_file()
    bldg_file = out_folder.joinpath('single-room', 'single-room.idm')
    content = bldg_file.read_text(encoding='UTF-8')
    assert 'CE-ZONE :N "Wände 木" :T ZONE' in content


def test_group_attribute():
    in_file = './tests/assets/rooms-with-zone-properties.hbjson'
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    model = Model.from_hbjson(in_file)
    outf = model_to_idm(model, out_folder.as_posix(), name='rooms-with-zone-properties', debug=True)
    assert outf.is_file()
    bldg_file = out_folder.joinpath(
        'rooms-with-zone-properties', 'rooms-with-zone-properties', '102.idm'
    )
    content = bldg_file.read_text(encoding='UTF-8')
    assert '(:PAR :N GROUP :V "Lobby")' in content


def test_template_idm():
    in_file = './tests/assets/revit_sample_model_wall_finish.hbjson'
    tpl_file = pathlib.Path('./tests/assets/Template.idm')
    tpl_hash = hashlib.sha256(tpl_file.read_bytes()).hexdigest()

    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    model = Model.from_hbjson(in_file)
    outf = model_to_idm(
        model, out_folder.as_posix(), name='revit_from_template',
        debug=True, template_idm=tpl_file
    )
    assert outf.is_file()
    assert hashlib.sha256(tpl_file.read_bytes()).hexdigest() == tpl_hash

    re_ext = out_folder.joinpath('revit_from_template_extracted')
    if re_ext.exists():
        import shutil
        shutil.rmtree(re_ext)
    re_ext.mkdir(parents=True, exist_ok=True)
    unzip_idm_to_folder(outf, re_ext)

    bldg_text = re_ext.joinpath('revit_from_template.idm').read_text(encoding='utf-8')
    assert '(DOCUMENT-HEADER :TYPE BUILDING :N "revit_from_template"' in bldg_text
    assert '(:RES :N LOCATION :V "Dusseldorf")' in bldg_text
    assert '(:RES :N CLIMATE-DEF :V "TRY2045_511977067915_Jahr")' in bldg_text
    assert '((ZONE-DEFAULTS :N "Lager Technik"' in bldg_text
    assert '((AH-MACRO :N "Labor 1"' in bldg_text
    assert '((SHADING-BUILDING :N "Shading Building 1"' in bldg_text
    assert '((AGGREGATE :N ARCDATA)' in bldg_text
    assert '((AGGREGATE-VTK :N "CL_W1" :T PICT3D)' in bldg_text
    assert '((CE-SECTION :N "Level_-4.86_0_0_SEC-z-b"' in bldg_text
    assert '((CE-SECTION :N "Level_-0.55_0_0_SEC"' in bldg_text
    assert '((CE-ZONE :N "Kitchen & Dining 101" :T ZONE))' in bldg_text
    assert bldg_text.rstrip().endswith(';[end of revit_from_template.idm]')

    # Verify Level_0.0_0_0_SEC was replaced by the model's geometry, not duplicated
    blocks = parse_idm_blocks(bldg_text)
    level_0_secs = [
        c for k, c in blocks
        if k == 'expr' and get_expr_info(c) == ('CE-SECTION', 'Level_0.0_0_0_SEC')
    ]
    assert len(level_0_secs) == 1
    assert '143.0' not in level_0_secs[0]

    # Verify template subfolder contents and model room files are both present
    sub = re_ext.joinpath('revit_from_template')
    assert sub.joinpath('DAYLIGHT-DF.H5').is_file()
    assert sub.joinpath('b1.idm').is_file()
    assert ';[end of revit_from_template\\b1.idm]' in sub.joinpath('b1.idm').read_text(encoding='utf-8')
    assert sub.joinpath('Kitchen & Dining 101.idm').is_file()
    assert ';[end of revit_from_template\\Kitchen & Dining 101.idm]' in sub.joinpath(
        'Kitchen & Dining 101.idm'
    ).read_text(encoding='utf-8')


def test_template_idm_preserves_existing_zones_and_updates_project_info():
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)

    base_model = Model.from_hbjson('./tests/assets/single-room.hbjson')
    base_idm = model_to_idm(base_model, out_folder.as_posix(), name='base_tpl')
    base_hash = hashlib.sha256(base_idm.read_bytes()).hexdigest()

    add_model = Model.from_hbjson('./tests/assets/rooms-with-zone-properties.hbjson')
    loc = Location(city='Chicago', country='USA', latitude=41.98, longitude=-87.9, time_zone=-6, elevation=201)
    pinfo = ProjectInfo(location=loc)
    pinfo.north_angle = 25

    merged_idm = model_to_idm(
        add_model, out_folder.as_posix(), name='merged_with_pi',
        project_info=pinfo, debug=True, template_idm=base_idm
    )
    assert hashlib.sha256(base_idm.read_bytes()).hexdigest() == base_hash

    bldg_text = out_folder.joinpath('merged_with_pi', 'merged_with_pi.idm').read_text(encoding='utf-8')
    assert '((LOCATION :N "Chicago"' in bldg_text
    assert '(:RES :N LOCATION :V "Chicago")' in bldg_text
    assert '(:PAR :N ORIENTATION :V -25.0)' in bldg_text
    assert '((CE-ZONE :N "Wände 木" :T ZONE))' in bldg_text
    assert '((CE-ZONE :N "102" :T ZONE))' in bldg_text
    assert '((CE-SECTION :N "Level_3.21_0_0_SEC"' in bldg_text
    assert out_folder.joinpath('merged_with_pi', 'merged_with_pi', 'Wände 木.idm').is_file()
    assert out_folder.joinpath('merged_with_pi', 'merged_with_pi', '102.idm').is_file()


def test_template_idm_never_overwrites():
    model = Model.from_hbjson('./tests/assets/single-room.hbjson')
    tpl_file = pathlib.Path('./tests/assets/Template.idm')
    with pytest.raises(ValueError):
        model_to_idm(
            model, tpl_file.parent.as_posix(), name='Template', template_idm=tpl_file
        )
    with pytest.raises(FileNotFoundError):
        model_to_idm(
            model, './tests/assets/temp', name='missing_tpl_out',
            template_idm='./tests/assets/does_not_exist.idm'
        )


def test_template_idm_with_epw():
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    prn_dir = out_folder.joinpath('prn_test')
    prn_dir.mkdir(parents=True, exist_ok=True)

    model = Model.from_hbjson('./tests/assets/single-room.hbjson')
    tpl_file = pathlib.Path('./tests/assets/Template.idm')
    pinfo = ProjectInfo(weather_urls=['./tests/assets/epw/chicago.epw'])

    old_prn_folder = folders.default_prn_folder
    try:
        folders.default_prn_folder = prn_dir.as_posix()
        outf = model_to_idm(
            model, out_folder.as_posix(), name='epw_from_tpl',
            project_info=pinfo, debug=True, template_idm=tpl_file
        )
    finally:
        folders.default_prn_folder = old_prn_folder

    assert outf.is_file()
    bldg_text = out_folder.joinpath('epw_from_tpl', 'epw_from_tpl.idm').read_text(encoding='utf-8')
    assert '((CLIMATE-DEF :N "Chicago Ohare Intl Ap-' in bldg_text
    assert '(:RES :N CLIMATE-DEF :V "Chicago Ohare Intl Ap-' in bldg_text
    assert ':DOCUMENT-PATH "clim:chicago.prn" :SF "clim:chicago.prn"' in bldg_text
    assert '(:VAR :N TAIR :V -6.10 :AS 2)' in bldg_text or '(:VAR :N TAIR :V -6.1' in bldg_text
    assert '((CE-ZONE :N "Wände 木" :T ZONE))' in bldg_text


@pytest.mark.parametrize('version', ['5.00001', '5.11001', '5.2', '5.3'])
def test_ida_ice_version(version):
    in_file = './tests/assets/single-room.hbjson'
    out_folder = pathlib.Path('./tests/assets/temp')
    out_folder.mkdir(parents=True, exist_ok=True)
    model = Model.from_hbjson(in_file)
    name = f'single-room-{version.replace(".", "_")}'
    outf = model_to_idm(
        model, out_folder.as_posix(), name=name,
        ida_ice_version=version, debug=True
    )
    assert outf.is_file()

    bldg_file = out_folder.joinpath(name, f'{name}.idm')
    bldg_lines = bldg_file.read_text(encoding='utf-8-sig').splitlines()
    assert bldg_lines[0] == f';IDA {version} Data UTF-8'
    assert f'(ICE :VER {version})' in bldg_lines[1]

    sub_folder = out_folder.joinpath(name, name)
    for fname in ('plant.idm', 'ahu.idm', 'electrical system.idm', 'Wände 木.idm'):
        lines = sub_folder.joinpath(fname).read_text(encoding='utf-8-sig').splitlines()
        assert lines[0] == f';IDA {version} Data UTF-8', fname
        assert f'(ICE :VER {version})' in lines[1], fname

    ahu_idc_lines = sub_folder.joinpath('ahu.idc').read_text(encoding='utf-8-sig').splitlines()
    assert ahu_idc_lines[0] == f';IDA {version} Form UTF-8'


def test_ida_ice_version_signature():
    import inspect
    params = list(inspect.signature(model_to_idm).parameters.values())
    names = [p.name for p in params]
    assert names.index('ida_ice_version') == names.index('max_adjacent_sub_face_dist') + 1
    assert names.index('debug') == names.index('ida_ice_version') + 1
    assert inspect.signature(model_to_idm).parameters['ida_ice_version'].default == '5.2'

