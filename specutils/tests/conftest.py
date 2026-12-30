import pytest
import os
import urllib


def _idfn(val):
    """Generate ID for human-readable test log."""
    return val["filename"]


remote_access = lambda argvals: pytest.mark.parametrize(
    'remote_data_path', argvals, indirect=True, ids=_idfn, scope='function')


@pytest.fixture(scope='module')
def remote_data_path(request, tmp_path):
    """
    Remotely access the Zenodo deposition archive to retrieve the versioned
    test data.
    """
    # Make use of configuration option from pytest-remotedata in order to
    # control access to remote data.
    if request.config.getoption('remote_data', 'any') != 'any':
        pytest.skip()

    file_id, file_name = request.param.values()

    url = "https://zenodo.org/record/{}/files/{}?download=1".format(
        file_id, file_name)

    # Create a temporary directory that is automatically cleaned up when the
    # context is exited, removing any temporarily stored data.
    file_path = os.path.join(tmp_path, file_name)

    with urllib.request.urlopen(url) as r, open(file_path, 'wb') as tmp_file:
        tmp_file.write(r.read())

    # Yield only after the file is closed, so all of it has been written to disk
    yield file_path
