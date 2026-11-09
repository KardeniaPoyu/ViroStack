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
