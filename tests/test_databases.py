import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tarfile

import pytest


spec = importlib.util.spec_from_file_location('database_manager', Path(__file__).parents[1] / 'workflow/scripts/databases/manage.py')
manager = importlib.util.module_from_spec(spec)
spec.loader.exec_module(manager)


def resource():
    return {'version': '1.0', 'expected': ['genes.faa'], 'validator': 'fasta'}


def test_registration_is_read_only_and_content_changes_identity(tmp_path):
    source = tmp_path / 'db'
    source.mkdir()
    fasta = source / 'genes.faa'
    fasta.write_text('>a\nMKW\n')
    before = sorted(source.iterdir())
    first = manager.validate_resource(source, resource(), 'test')
    manager.write_receipt(first, tmp_path / 'receipts/test.json')
    assert sorted(source.iterdir()) == before
    fasta.write_text('>a\nMKK\n')
    second = manager.validate_resource(source, resource(), 'test')
    assert first['content_identity'] != second['content_identity']
    assert first['scientific_smoke'] == 'not_run'


def test_receipt_cannot_be_written_into_resource(tmp_path):
    (tmp_path / 'genes.faa').write_text('>a\nMKW\n')
    receipt = manager.validate_resource(tmp_path, resource(), 'test')
    with pytest.raises(manager.ResourceError, match='outside'):
        manager.write_receipt(receipt, tmp_path / 'receipt.json')


def test_empty_and_wrong_format_resources_fail(tmp_path):
    (tmp_path / 'genes.faa').touch()
    with pytest.raises(manager.ResourceError, match='empty'):
        manager.validate_resource(tmp_path, resource(), 'test')
    (tmp_path / 'genes.faa').write_text('<html>error</html>')
    with pytest.raises(manager.ResourceError, match='FASTA'):
        manager.validate_resource(tmp_path, resource(), 'test')


def test_structure_check_cannot_claim_content_identity(tmp_path):
    (tmp_path / 'genes.faa').write_text('>a\nMKW\n')
    receipt = manager.validate_resource(tmp_path, resource(), 'test', hash_files=False)
    assert receipt['content_identity'] is None
    assert receipt['validation_level'] == 'structure_checked'


def test_lock_does_not_steal_existing_owner(tmp_path):
    with manager.resource_lock(tmp_path, 'test', '1.0'):
        with pytest.raises(manager.ResourceError, match='locked'):
            with manager.resource_lock(tmp_path, 'test', '1.0'):
                pass
    assert not (tmp_path / '.locks/test-1.0.lock').exists()


@pytest.mark.parametrize('name,kind', [('../escaped', 'file'), ('/absolute', 'file'), ('link', 'symlink')])
def test_archive_traversal_and_links_rejected(tmp_path, name, kind):
    archive = tmp_path / 'source.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        info = tarfile.TarInfo(name)
        if kind == 'symlink':
            info.type = tarfile.SYMTYPE
            info.linkname = '../escaped'
            tar.addfile(info)
        else:
            info.size = 1
            tar.addfile(info, io.BytesIO(b'x'))
    with pytest.raises(manager.ResourceError):
        manager.extract(archive, tmp_path / 'out', 'tar.gz')
    assert not (tmp_path / 'escaped').exists()


def test_atomic_preparation_and_existing_identity(tmp_path, monkeypatch):
    raw = tmp_path / 'raw.tar.gz'
    with tarfile.open(raw, 'w:gz') as tar:
        data = b'>a\nMKW\n'
        info = tarfile.TarInfo('db/genes.faa')
        info.size = len(data)
        tar.addfile(info, io.BytesIO(data))
    definition = dict(resource(), access='automatic', source_url='https://example.invalid/archive', archive='tar.gz', strip_components=1)
    monkeypatch.setattr(manager, '_fetch', lambda url, path, sha: path.write_bytes(raw.read_bytes()))
    root = tmp_path / 'resources'
    receipt = manager.prepare_resource(root, definition, 'test')
    assert receipt['path'] == str(root / 'test/1.0/data')
    assert (root / 'test/1.0/manifest.json').exists()
    assert not (root / '.staging/test-1.0').exists()
    assert manager.prepare_resource(root, definition, 'test')['content_identity'] == receipt['content_identity']
    (root / 'test/1.0/data/genes.faa').write_text('>a\nMKA\n')
    with pytest.raises(manager.ResourceError, match='changed'):
        manager.prepare_resource(root, definition, 'test')


def test_failed_preparation_is_not_published(tmp_path, monkeypatch):
    definition = dict(resource(), access='automatic', source_url='https://example.invalid/archive', archive='none', archive_name='genes.faa')
    monkeypatch.setattr(manager, '_fetch', lambda url, path, sha: path.write_text('<html>error</html>'))
    with pytest.raises(manager.ResourceError):
        manager.prepare_resource(tmp_path, definition, 'test')
    assert not (tmp_path / 'test/1.0').exists()
    assert (tmp_path / '.staging/test-1.0/data/genes.faa').exists()


def test_registry_rejects_path_escape(tmp_path):
    registry = tmp_path / 'registry.yaml'
    registry.write_text('schema_version: 1\nresources:\n  test:\n    version: v1\n    expected: [../outside]\n')
    with pytest.raises(manager.ResourceError):
        manager.load_registry(registry)


def test_manual_resource_never_downloads(tmp_path):
    with pytest.raises(manager.ResourceError, match='manual'):
        manager.prepare_resource(tmp_path, dict(resource(), access='manual'), 'test')


class FakeResponse(io.BytesIO):
    def __init__(self, data, *, status=200, headers=None):
        super().__init__(data)
        self.status = status
        self.headers = headers or {}

    def geturl(self):
        return 'https://example.invalid/resource'


def test_http_resume_checks_validator_and_range(tmp_path, monkeypatch):
    archive = tmp_path / 'archive.tar.gz'
    part = tmp_path / 'archive.tar.gz.part'
    part.write_bytes(b'ABC')
    part.with_name(part.name + '.json').write_text(json.dumps({'url': 'https://example.invalid/resource', 'validator': '"v1"'}))
    seen = []

    def open_response(request, timeout):
        seen.append(request)
        return FakeResponse(b'DEF', status=206, headers={'Content-Range': 'bytes 3-5/6', 'Content-Length': '3', 'ETag': '"v1"'})

    monkeypatch.setattr(manager.urllib.request, 'urlopen', open_response)
    manager._fetch('https://example.invalid/resource', archive, hashlib.sha256(b'ABCDEF').hexdigest())
    assert archive.read_bytes() == b'ABCDEF'
    assert seen[0].get_header('Range') == 'bytes=3-'
    assert seen[0].get_header('If-range') == '"v1"'


def test_http_incomplete_and_wrong_checksum_are_not_published(tmp_path, monkeypatch):
    archive = tmp_path / 'archive.tar.gz'
    monkeypatch.setattr(manager.urllib.request, 'urlopen', lambda *a, **k: FakeResponse(b'abc', headers={'Content-Length': '6'}))
    with pytest.raises(manager.ResourceError, match='Incomplete'):
        manager._fetch('https://example.invalid/resource', archive, None)
    assert not archive.exists()
    monkeypatch.setattr(manager.urllib.request, 'urlopen', lambda *a, **k: FakeResponse(b'abc', headers={'Content-Length': '3'}))
    with pytest.raises(manager.ResourceError, match='checksum'):
        manager._fetch('https://example.invalid/resource', archive, '0' * 64)
    assert not archive.exists()


def test_http_same_archive_cannot_silently_change_source(tmp_path, monkeypatch):
    archive = tmp_path / 'archive.tar.gz'
    monkeypatch.setattr(manager.urllib.request, 'urlopen', lambda *a, **k: FakeResponse(b'abc', headers={'Content-Length': '3'}))
    manager._fetch('https://example.invalid/resource', archive, None)
    with pytest.raises(manager.ResourceError, match='source/checksum'):
        manager._fetch('https://another.invalid/resource', archive, None)


def test_database_builder_environment_matches_tools_and_yaml():
    import yaml
    root=Path(__file__).resolve().parents[1]
    for builder,env,tool in [('none','core-python',None),('diamond_protein','diamond','diamond'),('blast_nucleotide','blast','blast'),('hmmpress','hmmer','hmmer')]:
        assert manager.builder_environment({'builder':builder})==env
        config=yaml.safe_load((root/'workflow/envs'/f'{env}.yaml').read_text())
        deps=config['dependencies']
        assert any(str(x).startswith('pyyaml=') for x in deps)
        if tool:assert any(str(x).startswith(tool+'=') for x in deps)
    with pytest.raises(manager.ResourceError,match='Unsupported'):manager.builder_environment({'builder':'unknown'})


def dvf_fixture(path):
    path.mkdir()
    for size in ('0.15','0.3','0.5','1'):
        name=f'model_siamese_varlen_{size}k_fl10_fn1000_dn1000_ep30.pth'
        (path/name).write_bytes(b'model bytes are not loaded')
        (path/(name+'_after_Y_pred.txt')).write_text('0.1\n0.3\n0.9\n')
        (path/(name+'_after_Y_true.txt')).write_text('0\n0\n1\n')
    return path


def dvf_spec():
    registry=Path(__file__).resolve().parents[1]/'resources/databases/registry.yaml'
    return manager.load_registry(registry)['dvf_models']


def test_dvf_resource_requires_paired_calibration_and_records_identity(tmp_path):
    db=dvf_fixture(tmp_path/'dvf');spec=dvf_spec()
    first=manager.validate_resource(db,spec,'dvf_models')
    assert len(first['files'])==12 and all('/' not in key for key in first['files'])
    pred=next(db.glob('*0.15k*Y_pred*'));pred.write_text('0.2\n0.3\n0.9\n')
    second=manager.validate_resource(db,spec,'dvf_models')
    assert second['content_identity']!=first['content_identity']
    pred.unlink()
    with pytest.raises(manager.ResourceError):manager.validate_resource(db,spec,'dvf_models')


def test_dvf_rejects_duplicates_mismatch_and_nested_models(tmp_path):
    db=dvf_fixture(tmp_path/'dvf');spec=dvf_spec()
    original=next(db.glob('*0.3k*.pth'));duplicate=db/original.name.replace('_ep30','_ep31');duplicate.write_bytes(b'x')
    with pytest.raises(manager.ResourceError,match='exactly one'):manager.validate_resource(db,spec,'dvf_models')
    duplicate.unlink()
    pred=next(db.glob('*0.3k*Y_pred*'));pred.rename(db/pred.name.replace('_ep30','_ep99'))
    with pytest.raises(manager.ResourceError,match='do not match'):manager.validate_resource(db,spec,'dvf_models')
    for x in list(db.iterdir()):x.unlink()
    nested=dvf_fixture(db/'nested')
    with pytest.raises(manager.ResourceError,match='missing or empty'):manager.validate_resource(db,spec,'dvf_models')


def test_dvf_rejects_invalid_calibration(tmp_path):
    db=dvf_fixture(tmp_path/'dvf');spec=dvf_spec();pred=next(db.glob('*1k*Y_pred*'))
    for content in ('0.1\nNaN\n', 'invalid\n', ''):
        pred.write_text(content)
        with pytest.raises(manager.ResourceError):manager.validate_resource(db,spec,'dvf_models')
    pred.write_text('0.1\n0.3\n0.9\n')
    labels=next(db.glob('*1k*Y_true*'));labels.write_text('1\n0\n1\n')
    with pytest.raises(manager.ResourceError,match='empty null distribution'):manager.validate_resource(db,spec,'dvf_models')


def test_faprotax_and_vibrant_registry_contracts(tmp_path):
    registry=manager.load_registry(Path(__file__).resolve().parents[1]/'resources/databases/registry.yaml')
    fap=tmp_path/'fap';fap.mkdir();(fap/'FAPROTAX.txt').write_text('fixture')
    assert manager.validate_resource(fap,registry['faprotax'],'faprotax')['files']
    vib=tmp_path/'vib';vib.mkdir();spec=registry['vibrant']
    for gate in ('KEGG_profiles_prokaryotes.HMM','Pfam-A_v32.HMM','VOGDB94_phage.HMM'):
        for suffix in ('','.h3f','.h3i','.h3m','.h3p'):(vib/(gate+suffix)).write_text('x')
    assert len(manager.validate_resource(vib,spec,'vibrant')['files'])==15
    (vib/'VOGDB94_phage.HMM.h3i').unlink()
    with pytest.raises(manager.ResourceError):manager.validate_resource(vib,spec,'vibrant')


def test_dvf_scientific_identity_rechecks_membership_and_calibration(tmp_path):
    import sys
    from types import SimpleNamespace
    root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'workflow/scripts'))
    from control.identity import scientific_identity
    from control.config import ConfigError
    db=dvf_fixture(tmp_path/'dvf');receipt=manager.validate_resource(db,dvf_spec(),'dvf_models')
    manifest=tmp_path/'receipt.json';manifest.write_text(json.dumps(receipt))
    ctx=SimpleNamespace(repo=root, input_paths=set(), config={'samples':'unused','modules':{},'assay':'virome','project':{'id':'x'},'inputs':{}},project=tmp_path,sample_rows={},requirements=[{'kind':'database','name':'dvf_models'}],databases={'dvf_models':{'path':str(db),'version':'pytorch-protocol','manifest':str(manifest)}})
    scientific_identity(ctx)
    model=next(db.glob('*0.15k*.pth'));extra=db/model.name.replace('_ep30','_ep31');extra.write_bytes(b'x')
    with pytest.raises(ConfigError,match='exactly one'):scientific_identity(ctx)
    extra.unlink()
    next(db.glob('*0.15k*Y_pred*')).write_text('0.2\n0.3\n0.9\n')
    with pytest.raises(ConfigError,match='content changed'):scientific_identity(ctx)
