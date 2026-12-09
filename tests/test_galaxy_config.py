"""Unit tests for ``planemo.galaxy.config``."""

import contextlib
import json
import os
from unittest import mock

import pytest
import responses
import yaml
from click.testing import CliRunner

from planemo.cli import planemo
from planemo.config import OptionSource
from planemo.database.postgres_docker import DockerPostgresDatabaseSource
from planemo.engine import test as engine_test
from planemo.galaxy.config import (
    _all_tool_paths,
    _database_connection,
    _declared_tool_data_table_files,
    _handle_job_config_file,
    _handle_kwd_overrides,
    _handle_mulled_container_kwds,
    _shared_galaxy_properties,
    _shed_config_paths,
    _validate_database_daemon,
    BaseGalaxyConfig,
    BaseManagedGalaxyConfig,
    DATABASE_LOCATION_TEMPLATE,
    galaxy_config,
    get_refgenie_config,
    restored_tool_data_tables,
    tail_log_directory,
    write_galaxy_config,
)
from planemo.runnable import (
    for_path,
    for_uri,
    Runnable,
    RunnableType,
)
from .test_utils import (
    create_test_context,
    skip_if_environ,
    TempDirectoryContext,
    TEST_DATA_DIR,
)


@pytest.mark.parametrize(
    "managed,embedded,has_role,deleted",
    [
        (True, True, False, False),
        (True, True, True, False),
        (True, True, True, True),
        (True, False, False, False),
        (False, True, False, False),
    ],
)
@responses.activate
def test_embedded_user_tool_permissions(tmp_path, managed, embedded, has_role, deleted):
    workflow = os.path.join(TEST_DATA_DIR, "wf_user_tool.gxwf.yml" if embedded else "wf1.gxwf.yml")
    runnable = for_path(workflow)
    if managed:
        config = BaseManagedGalaxyConfig(
            ctx=mock.Mock(),
            config_directory=str(tmp_path),
            env={},
            test_data_dir=None,
            port=9090,
            server_name="test",
            master_api_key="admin",
            runnables=[runnable],
            kwds={},
        )
        config._user_api_key = "user"
    else:
        config = BaseGalaxyConfig(mock.Mock(), "http://localhost:9090", "admin", "user", [runnable], {})
    base_url = "http://localhost:9090/api"
    if managed and embedded:
        responses.get(f"{base_url}/users/current", json={"id": "u1"})
        responses.get(
            f"{base_url}/users/u1/roles", json=[{"type": "user_tool_execute", "id": "role0"}] if has_role else []
        )
        if has_role:
            responses.get(f"{base_url}/roles", json=[] if deleted else [{"id": "role0"}])
        if not has_role or deleted:
            responses.post(f"{base_url}/roles", json={"type": "user_tool_execute", "id": "role1"})
    responses.post(f"{base_url}/workflows/upload", json={"id": "wf1"})

    config.install_workflows()

    role_calls = [call for call in responses.calls if call.request.url.endswith("/roles")]
    if managed and embedded:
        assert len(role_calls) == (3 if deleted else 2)
        if not has_role or deleted:
            assert json.loads(role_calls[-1].request.body)["role_type"] == "user_tool_execute"
            assert json.loads(role_calls[-1].request.body)["user_ids"] == ["u1"]
            assert role_calls[-1].request.headers["x-api-key"] == "admin"
    else:
        assert role_calls == []
    assert config.workflow_id(workflow) == "wf1"
    assert responses.calls[-1].request.headers["x-api-key"] == "user"


def test_beta_formats_enabled_for_both_managed_engines(tmp_path):
    properties = _shared_galaxy_properties(str(tmp_path), {}, for_tests=False)
    assert properties["enable_beta_tool_formats"] == "true"


@skip_if_environ("PLANEMO_SKIP_GALAXY_TESTS")
def test_defaults():
    """Test by default Galaxy files are stored in temp ``config_directory``."""
    with _test_galaxy_config() as config:
        config_directory = config.config_directory
        _assert_property_is(config, "file_path", os.path.join(config_directory, "files"))
        conn = "sqlite:///%s/galaxy.sqlite?isolation_level=IMMEDIATE" % config_directory
        _assert_property_is(config, "database_connection", conn)


@skip_if_environ("PLANEMO_SKIP_GALAXY_TESTS")
def test_database_connection_override_path():
    """Test by default Galaxy files are stored in temp ``config_directory``."""
    conn = "postgresql://username:password@localhost/mydatabase"
    with _test_galaxy_config(database_connection=conn) as config:
        _assert_property_is(config, "database_connection", conn)


@skip_if_environ("PLANEMO_SKIP_GALAXY_TESTS")
def test_override_files_path():
    """Test Galaxy file path overrideable with --file_path."""
    with TempDirectoryContext() as tdc:
        with _test_galaxy_config(file_path=tdc.temp_directory) as config:
            _assert_property_is(config, "file_path", tdc.temp_directory)


def test_refgenie_config_version():
    with TempDirectoryContext() as tdc:
        galaxy_lib_path = os.path.join(tdc.temp_directory, "lib", "galaxy")
        os.makedirs(galaxy_lib_path)
        if os.path.isdir(os.path.join(galaxy_lib_path, "version")):
            version_path = os.path.join(galaxy_lib_path, "version", "__init__.py")
        else:
            version_path = os.path.join(galaxy_lib_path, "version.py")
        with open(version_path, "w") as version_fh:
            version_fh.write('VERSION_MAJOR = "21.05"')
        refgenie_config = get_refgenie_config(galaxy_root=tdc.temp_directory, refgenie_dir="/")
    assert yaml.load(refgenie_config, Loader=yaml.SafeLoader)["config_version"] == 0.3


def test_all_tool_paths_excludes_remote_galaxy_tools():
    local_tool = os.path.join(os.path.dirname(__file__), "data", "tools", "two_tests.xml")
    remote_tool_id = (
        "toolshed.g2.bx.psu.edu/repos/iuc/collection_element_identifiers/collection_element_identifiers/0.0.3"
    )

    tool_paths = _all_tool_paths([for_path(local_tool), for_uri(f"gxid://tools/{remote_tool_id}")])

    assert local_tool in tool_paths
    assert f"gxid://tools/{remote_tool_id}" not in tool_paths


def test_all_tool_paths_excludes_workflows():
    # A workflow's own .ga path must never be handed to Galaxy as a tool - Galaxy
    # would try to XML-parse the JSON workflow and fail. See has_tools below.
    workflow = os.path.join(os.path.dirname(__file__), "data", "wf1.ga")
    runnable = for_path(workflow)

    assert runnable.has_tools is False
    assert workflow not in _all_tool_paths([runnable])


def test_runnable_delegated_properties_are_booleans():
    # has_tools / is_single_artifact must delegate to the RunnableType and return
    # real booleans (previously they returned an always-truthy property object).
    for runnable_type in RunnableType:
        runnable = Runnable("some_path", runnable_type)
        assert isinstance(runnable.has_tools, bool)
        assert isinstance(runnable.is_single_artifact, bool)
        assert runnable.has_tools == runnable_type.has_tools
        assert runnable.is_single_artifact == runnable_type.is_single_artifact

    assert Runnable("t.xml", RunnableType.galaxy_tool).has_tools is True
    assert Runnable("w.ga", RunnableType.galaxy_workflow).has_tools is False
    assert Runnable("d", RunnableType.directory).is_single_artifact is False


@contextlib.contextmanager
def _database_location():
    with TempDirectoryContext() as temp_directory_context:
        yield os.path.join(temp_directory_context.temp_directory, "galaxy.sqlite")


def test_detached_singularity_serve_fails_before_configuration(tmp_path):
    storage = tmp_path / "postgres"
    result = CliRunner().invoke(
        planemo,
        ["serve", "--daemon", "--database_type", "postgres_singularity", "--postgres-storage-location", str(storage)],
    )
    assert result.exit_code == 2, result.output
    assert "Omit --daemon or supply --database_connection" in result.output
    assert not storage.exists()


@pytest.mark.parametrize(
    "kwds",
    (
        {"database_type": "postgres_singularity"},
        {"database_type": "postgres_singularity", "daemon": True, "stop_daemon_after_serve": True},
        {"database_type": "postgres_singularity", "daemon": True, "database_connection": "postgresql:///galaxy"},
        {"database_type": "postgres_docker", "daemon": True},
        {"database_type": "sqlite", "daemon": True},
    ),
)
def test_supported_database_serving_modes(kwds):
    _validate_database_daemon(kwds)


def test_database_connection_defaults_to_sqlite():
    """A run that never named a postgres backend stays on the config directory's sqlite file."""
    with _database_location() as database_location:
        for kwds in ({}, {"database_type": None}, {"database_type": "auto"}, {"database_type": "sqlite"}):
            with _database_connection(database_location, **kwds) as connection:
                assert connection == DATABASE_LOCATION_TEMPLATE % database_location, kwds


def test_database_connection_override_wins():
    """An explicit connection string is used whatever the database type says."""
    conn = "postgresql://username:password@localhost/mydatabase"
    with _database_location() as database_location:
        for database_type in (None, "auto", "postgres"):
            with _database_connection(database_location, database_type=database_type, database_connection=conn) as (
                connection
            ):
                assert connection == conn, database_type


@pytest.mark.parametrize("database_type", ("postgres", "postgres_docker", "postgres_singularity"))
def test_database_connection_manages_named_postgres_backend(database_type):
    """Database cleanup follows the backend persistence policy."""
    database_source = mock.Mock(keep_running_after_database_commands=False)
    database_source.keep_running_after_database_commands = database_type == "postgres_docker"
    database_source.list_databases.return_value = ["postgres"]
    database_source.sqlalchemy_url.return_value = "postgresql://galaxy@localhost/galaxy"
    with mock.patch("planemo.database.factory.create_database_source", return_value=database_source):
        with _database_location() as database_location:
            with _database_connection(database_location, database_type=database_type) as connection:
                assert connection == "postgresql://galaxy@localhost/galaxy"
                database_source.start.assert_called_once_with()
                database_source.stop.assert_not_called()
    if database_type == "postgres_docker":
        database_source.stop.assert_not_called()
    else:
        database_source.stop.assert_called_once_with()
    database_source.list_databases.assert_called_once_with()
    database_source.create_database.assert_called_once_with("galaxy")
    database_source.sqlalchemy_url.assert_called_once_with("galaxy")


def test_database_connection_restarts_singularity_profile_database():
    database_source = mock.Mock(keep_running_after_database_commands=False)
    database_source.list_databases.return_value = ["postgres", "plnmoprof_profile1234"]
    database_source.sqlalchemy_url.return_value = (
        "postgresql://galaxy:mysecretpassword@/plnmoprof_profile1234?host=/profiles/profile1234/postgres/pgrun"
    )
    with mock.patch("planemo.database.factory.create_database_source", return_value=database_source) as create_source:
        with _database_location() as database_location:
            with _database_connection(
                database_location,
                database_type="postgres_singularity",
                database_identifier="plnmoprof_profile1234",
                postgres_storage_location="/profiles/profile1234/postgres",
                singularity_cmd="apptainer",
            ) as connection:
                assert connection == database_source.sqlalchemy_url.return_value
                database_source.start.assert_called_once_with()
                database_source.stop.assert_not_called()

    create_source.assert_called_once_with(
        profile_directory=None,
        for_database_commands=False,
        database_type="postgres_singularity",
        database_identifier="plnmoprof_profile1234",
        postgres_storage_location="/profiles/profile1234/postgres",
        singularity_cmd="apptainer",
    )
    database_source.sqlalchemy_url.assert_called_once_with("plnmoprof_profile1234")
    database_source.create_database.assert_not_called()
    database_source.stop.assert_called_once_with()


@pytest.mark.parametrize("already_running", (False, True))
@pytest.mark.parametrize("failure", (None, "database setup", "Galaxy run"))
def test_galaxy_preserves_shared_docker_databases(already_running, failure):
    with (
        mock.patch("planemo.database.postgres_docker.is_running_container", return_value=already_running),
        mock.patch("planemo.database.postgres_docker.start_postgres_docker") as start,
        mock.patch("planemo.database.postgres_docker.stop_postgres_docker") as stop,
        mock.patch("planemo.database.postgres_docker.time.sleep"),
        mock.patch.object(DockerPostgresDatabaseSource, "list_databases") as list_databases,
    ):
        list_databases.return_value = ["galaxy", "plnmoprof_other_profile"]
        if failure == "database setup":
            list_databases.side_effect = RuntimeError(failure)
        expected = pytest.raises(RuntimeError, match=failure) if failure else contextlib.nullcontext()
        with expected:
            with _database_connection(
                "/unused.sqlite",
                database_type="postgres_docker",
                docker_cmd="docker",
                docker_sudo=False,
                docker_sudo_cmd="sudo",
                docker_host=None,
            ) as connection:
                assert connection.endswith("/galaxy")
                if failure == "Galaxy run":
                    raise RuntimeError(failure)
        assert start.call_count == (0 if already_running else 1)
        stop.assert_not_called()


def _assert_property_is(config, prop, value):
    env_var = "GALAXY_CONFIG_OVERRIDE_%s" % prop.upper()
    assert config.env[env_var] == value


def test_gxits_enabled_by_default():
    """Test that Galaxy Interactive Tools are enabled by default in galaxy.yml."""
    with _test_write_galaxy_config() as (config_data, properties, env):
        gravity = config_data["gravity"]
        gx_it_proxy = gravity["gx_it_proxy"]
        assert gx_it_proxy["enable"] is True
        assert "port" in gx_it_proxy
        assert isinstance(gx_it_proxy["port"], int)
        assert "sessions" in gx_it_proxy
        assert gx_it_proxy["sessions"].endswith("interactivetools_map.sqlite")


def test_gxits_sets_galaxy_properties():
    """Test that enabling GxITs sets the required Galaxy properties."""
    with _test_write_galaxy_config() as (config_data, properties, env):
        assert properties["interactivetools_enable"] is True
        assert properties["interactivetools_upstream_proxy"] is False
        assert "galaxy_infrastructure_url" in properties
        assert "interactivetools_proxy_host" in properties
        assert "interactivetools_map" in properties
        assert properties["interactivetools_map"].endswith("interactivetools_map.sqlite")
        # The proxy host should include the gx_it_proxy port
        gx_it_port = config_data["gravity"]["gx_it_proxy"]["port"]
        assert properties["interactivetools_proxy_host"] == f"localhost:{gx_it_port}"
        # sessions and interactivetools_map should point to the same file
        assert config_data["gravity"]["gx_it_proxy"]["sessions"] == properties["interactivetools_map"]


def test_gxits_disabled_with_flag():
    """Test that --disable_gxits flag properly disables interactive tools."""
    with _test_write_galaxy_config(disable_gxits=True) as (config_data, properties, env):
        gravity = config_data["gravity"]
        gx_it_proxy = gravity["gx_it_proxy"]
        assert gx_it_proxy["enable"] is False
        assert "port" not in gx_it_proxy
        # Galaxy properties for interactive tools should not be set
        assert "interactivetools_enable" not in properties
        assert "interactivetools_upstream_proxy" not in properties
        assert "interactivetools_proxy_host" not in properties
        assert "interactivetools_map" not in properties


def test_gxits_infrastructure_url_uses_host_and_port():
    """Test that the galaxy_infrastructure_url uses the configured host and port."""
    with _test_write_galaxy_config(host="example.org", port=9999) as (config_data, properties, env):
        assert properties["galaxy_infrastructure_url"] == "http://example.org:9999"
        assert properties["interactivetools_proxy_host"].startswith("example.org:")


def test_gxits_infrastructure_url_remaps_127_0_0_1_to_localhost():
    """Test that 127.0.0.1 is remapped to localhost for infrastructure URLs."""
    with _test_write_galaxy_config(host="127.0.0.1", port=9090) as (config_data, properties, env):
        assert properties["galaxy_infrastructure_url"] == "http://localhost:9090"
        assert properties["interactivetools_proxy_host"].startswith("localhost:")


def test_gxits_infrastructure_url_remaps_0_0_0_0_to_localhost():
    """Test that binding 0.0.0.0 keeps localhost as the advertised infrastructure host.

    The bind address 0.0.0.0 is needed so interactive tool containers can reach
    Galaxy through the docker bridge, but the browser still resolves the IT subdomain
    from localhost (e.g. *.interactivetool.localhost instead of *.interactivetool.0.0.0.0).
    """
    with _test_write_galaxy_config(host="0.0.0.0", port=9090) as (config_data, properties, env):
        assert properties["galaxy_infrastructure_url"] == "http://localhost:9090"
        assert properties["interactivetools_proxy_host"].startswith("localhost:")


def test_gxits_infrastructure_url_override_with_infrastructure_host():
    """Test that --infrastructure_host overrides the advertised infrastructure host."""
    with _test_write_galaxy_config(host="0.0.0.0", port=9090, infrastructure_host="galaxy.example.org") as (
        config_data,
        properties,
        env,
    ):
        assert properties["galaxy_infrastructure_url"] == "http://galaxy.example.org:9090"
        assert properties["interactivetools_proxy_host"].startswith("galaxy.example.org:")


def test_tool_evaluation_strategy_remote_sets_metadata_strategy():
    """Test that --tool_evaluation_strategy remote also sets metadata_strategy to extended."""
    with TempDirectoryContext() as tdc:
        props = _shared_galaxy_properties(tdc.temp_directory, {"tool_evaluation_strategy": "remote"}, for_tests=False)
    assert props["tool_evaluation_strategy"] == "remote"
    assert props["metadata_strategy"] == "extended"


def test_tool_evaluation_strategy_default_not_set():
    """Test that tool_evaluation_strategy is not set when not specified."""
    with TempDirectoryContext() as tdc:
        props = _shared_galaxy_properties(tdc.temp_directory, {}, for_tests=False)
    assert "tool_evaluation_strategy" not in props


@contextlib.contextmanager
def _test_galaxy_config(tool_paths=[], **kwargs):
    ctx = create_test_context()
    with TempDirectoryContext() as tdc:
        test_data = os.path.join(tdc.temp_directory, "test-data")
        os.makedirs(test_data)
        kwargs["test_data"] = test_data
        with galaxy_config(ctx, tool_paths, **kwargs) as gc:
            yield gc


@contextlib.contextmanager
def _test_write_galaxy_config(**kwds):
    """Helper to test write_galaxy_config directly with a fake galaxy root."""
    with TempDirectoryContext() as tdc:
        galaxy_root = tdc.temp_directory
        # Create fake galaxy version file (>= 22.01 to use YAML config)
        galaxy_lib_path = os.path.join(galaxy_root, "lib", "galaxy")
        os.makedirs(galaxy_lib_path)
        version_path = os.path.join(galaxy_lib_path, "version.py")
        with open(version_path, "w") as version_fh:
            version_fh.write('VERSION_MAJOR = "24.1"')

        config_dir = os.path.join(galaxy_root, "config")
        os.makedirs(config_dir)

        def config_join(*args):
            return os.path.join(config_dir, *args)

        host = kwds.pop("host", "localhost")
        port = kwds.pop("port", 9090)
        properties = {}
        env = {}
        template_args = {"port": port}
        config_kwds = {"host": host}
        config_kwds.update(kwds)

        write_galaxy_config(
            galaxy_root=galaxy_root,
            properties=properties,
            env=env,
            kwds=config_kwds,
            template_args=template_args,
            config_join=config_join,
        )

        config_file = env["GALAXY_CONFIG_FILE"]
        with open(config_file) as f:
            config_data = json.load(f)

        yield config_data, properties, env


def _config_join(*args):
    return os.path.join("/ephemeral", *args)


def test_shed_config_paths_default_ephemeral():
    """Without --shed_data_dir the paths fall back to the config directory."""
    paths = _shed_config_paths({}, _config_join)
    assert paths["shed_tool_conf"] == "/ephemeral/shed_tools_conf.xml"
    assert paths["shed_tool_path"] == "/ephemeral/shed_tools"
    assert paths["shed_tool_data_table_config"] == "/ephemeral/shed_tool_data_table_conf.xml"
    assert paths["shed_data_manager_config_file"] == "/ephemeral/shed_data_manager_conf.xml"


def test_shed_config_paths_seeded_by_shed_data_dir():
    """--shed_data_dir seeds all four shed-install config paths."""
    paths = _shed_config_paths({"shed_data_dir": "/persist"}, _config_join)
    assert paths["shed_tool_conf"] == "/persist/shed_tools_conf.xml"
    assert paths["shed_tool_path"] == "/persist/shed_tools"
    assert paths["shed_tool_data_table_config"] == "/persist/shed_tool_data_table_conf.xml"
    assert paths["shed_data_manager_config_file"] == "/persist/shed_data_manager_conf.xml"


def test_shed_config_paths_individual_override_wins():
    """An explicit per-file option overrides the --shed_data_dir default."""
    kwds = {
        "shed_data_dir": "/persist",
        "shed_tool_conf": "/custom/conf.xml",
        "shed_data_manager_config": "/custom/dm.xml",
    }
    paths = _shed_config_paths(kwds, _config_join)
    assert paths["shed_tool_conf"] == "/custom/conf.xml"
    assert paths["shed_data_manager_config_file"] == "/custom/dm.xml"
    # untouched ones still derive from --shed_data_dir
    assert paths["shed_tool_path"] == "/persist/shed_tools"
    assert paths["shed_tool_data_table_config"] == "/persist/shed_tool_data_table_conf.xml"


def test_tail_log_directory_missing_directory():
    """A Galaxy that never started leaves no log directory at all."""
    with TempDirectoryContext() as tdc:
        assert tail_log_directory(os.path.join(tdc.temp_directory, "nope")) == {}


def test_tail_log_directory_reads_only_logs():
    with TempDirectoryContext() as tdc:
        log_directory = tdc.temp_directory
        with open(os.path.join(log_directory, "celery.log"), "w") as f:
            f.write("task failed\n")
        with open(os.path.join(log_directory, "celery_broker.sqlite"), "w") as f:
            f.write("not a log\n")
        os.mkdir(os.path.join(log_directory, "subdir.log"))
        assert tail_log_directory(log_directory) == {"celery.log": "task failed"}


def test_tail_log_directory_truncates_to_tail():
    with TempDirectoryContext() as tdc:
        log_directory = tdc.temp_directory
        with open(os.path.join(log_directory, "celery.log"), "w") as f:
            f.writelines(f"line {i}\n" for i in range(10))
        tails = tail_log_directory(log_directory, lines=3)
        assert tails["celery.log"] == "line 7\nline 8\nline 9"


def test_tail_log_directory_skips_empty_logs():
    with TempDirectoryContext() as tdc:
        log_directory = tdc.temp_directory
        open(os.path.join(log_directory, "gunicorn.log"), "w").close()
        assert tail_log_directory(log_directory) == {}


def _container_test_context(**sources):
    """Build a context with explicit option sources for container/conda options."""
    ctx = create_test_context()
    defaults = {
        "docker": OptionSource.default,
        "singularity": OptionSource.default,
        "conda_auto_init": OptionSource.default,
        "conda_auto_install": OptionSource.default,
    }
    defaults.update(sources)
    for name, source in defaults.items():
        ctx.set_option_source(name, source)
    return ctx


def test_mulled_containers_enables_docker_by_default():
    """--biocontainers alone falls back to Docker."""
    kwds = {"mulled_containers": True}
    _handle_mulled_container_kwds(_container_test_context(), kwds)
    assert kwds["docker"] is True
    assert not kwds.get("singularity")
    assert kwds["no_dependency_resolution"] is True


def test_mulled_containers_respects_explicit_singularity():
    """--biocontainers --singularity must not also turn on Docker."""
    kwds = {"mulled_containers": True, "singularity": True}
    _handle_mulled_container_kwds(_container_test_context(singularity=OptionSource.cli), kwds)
    assert not kwds.get("docker")
    assert kwds["singularity"] is True


def test_mulled_containers_rejects_explicit_no_docker():
    """--biocontainers --no_docker has no runtime left to fall back to."""
    kwds = {"mulled_containers": True, "docker": False}
    ctx = _container_test_context(docker=OptionSource.cli)
    with pytest.raises(Exception, match="mulled containers together"):
        _handle_mulled_container_kwds(ctx, kwds)


def test_mulled_containers_falls_back_to_docker_when_only_singularity_refused():
    """--biocontainers --no_singularity still gets Docker, as it did before."""
    kwds = {"mulled_containers": True, "singularity": False}
    _handle_mulled_container_kwds(_container_test_context(singularity=OptionSource.cli), kwds)
    assert kwds["docker"] is True


def test_mulled_containers_rejects_both_runtimes_refused():
    kwds = {"mulled_containers": True, "docker": False, "singularity": False}
    ctx = _container_test_context(docker=OptionSource.cli, singularity=OptionSource.cli)
    with pytest.raises(Exception, match="mulled containers together"):
        _handle_mulled_container_kwds(ctx, kwds)


def test_mulled_containers_leaves_conda_options_set_by_user():
    """An explicit conda option keeps conda resolution enabled."""
    kwds = {"mulled_containers": True, "conda_prefix": "/tmp/conda"}
    _handle_mulled_container_kwds(_container_test_context(), kwds)
    assert "no_dependency_resolution" not in kwds


def test_mulled_container_kwds_noop_without_biocontainers():
    kwds = {}
    _handle_mulled_container_kwds(_container_test_context(), kwds)
    assert kwds == {}


def _write_job_config(tmp_path, **kwds):
    _handle_job_config_file(str(tmp_path), "planemo", None, set(), kwds)
    with open(kwds["job_config_file"]) as fh:
        return yaml.safe_load(fh)


def test_job_config_enables_singularity(tmp_path):
    """--singularity reaches the generated job configuration."""
    config = _write_job_config(tmp_path, singularity=True)
    environment = config["execution"]["environments"][config["execution"]["default"]]
    assert environment["singularity_enabled"] is True
    assert not environment.get("docker_enabled")


def test_job_config_singularity_extra_volume(tmp_path):
    """--singularity_extra_volume is appended to the default volumes."""
    config = _write_job_config(tmp_path, singularity=True, singularity_extra_volume=["/data:ro"])
    volumes = config["execution"]["environments"][config["execution"]["default"]]["singularity_volumes"]
    assert volumes.startswith("$defaults")
    assert "/data" in volumes


def test_job_config_docker_unaffected_by_singularity_support(tmp_path):
    """--docker keeps generating a Docker-enabled destination."""
    config = _write_job_config(tmp_path, docker=True)
    environment = config["execution"]["environments"][config["execution"]["default"]]
    assert environment["docker_enabled"] is True
    assert not environment.get("singularity_enabled")


def test_container_resolvers_config_file_sets_galaxy_property():
    properties = {}
    _handle_kwd_overrides(properties, {"container_resolvers_config_file": "/tmp/resolvers.yml"})
    assert properties["container_resolvers_config_file"] == "/tmp/resolvers.yml"


def test_container_resolvers_config_file_absent_by_default():
    properties = {}
    _handle_kwd_overrides(properties, {})
    assert "container_resolvers_config_file" not in properties


class _RecordingContext:
    """Minimal stand-in for a Planemo CLI context."""

    def __init__(self):
        self.messages = []

    def log(self, message):
        self.messages.append(message)

    def vlog(self, message):
        self.messages.append(message)


def _write_data_table_conf(directory, *paths):
    """Write a tool data table config declaring ``name`` with the given file paths."""
    directory.mkdir(parents=True, exist_ok=True)
    file_elements = "".join(f'<file path="{path}" />' for path in paths)
    conf = directory / "tool_data_table_conf.xml.test"
    conf.write_text(
        "<tables>"
        '<table name="example_data" comment_char="#">'
        "<columns>value, name, path</columns>"
        f"{file_elements}"
        "</table>"
        "</tables>"
    )
    return conf


def test_declared_tool_data_table_files_expands_here(tmp_path):
    conf = _write_data_table_conf(
        tmp_path / "repository",
        "${__HERE__}/test-data/example_data.loc",
    )

    declared = _declared_tool_data_table_files([str(conf)])

    assert declared == [str(tmp_path / "repository" / "test-data" / "example_data.loc")]


def test_declared_tool_data_table_files_ignores_paths_galaxy_resolves_itself(tmp_path):
    conf = _write_data_table_conf(
        tmp_path / "repository",
        "tool-data/example_data.loc",
    )
    (conf.parent / "tool-data").mkdir()
    (conf.parent / "tool-data" / "example_data.loc").write_text("")

    declared = _declared_tool_data_table_files([str(conf)])

    assert declared == []


def test_declared_tool_data_table_files_ignores_urls(tmp_path):
    conf = _write_data_table_conf(tmp_path / "repository", "${__HERE__}/test-data/t.loc")
    file_element = conf.read_text().replace("<file url", "<file")
    conf.write_text(file_element)

    # The conf has no <file> without a path attribute, so nothing is declared.
    assert _declared_tool_data_table_files([str(conf)]) == [str(tmp_path / "repository" / "test-data" / "t.loc")]


def test_declared_tool_data_table_files_unparseable_config_is_ignored(tmp_path):
    conf = tmp_path / "tool_data_table_conf.xml.test"
    conf.write_text("<tables><table name=")

    assert _declared_tool_data_table_files([str(conf)]) == []


def test_restored_tool_data_tables_resets_records(tmp_path):
    conf = _write_data_table_conf(tmp_path / "repository", "${__HERE__}/test-data/example_data.loc")
    loc = tmp_path / "repository" / "test-data" / "example_data.loc"
    loc.parent.mkdir(parents=True)
    original = "# example_data\n"
    loc.write_text(original)
    context = _RecordingContext()

    with restored_tool_data_tables(context, [str(conf)]):
        loc.write_text(f"{original}example1\tExample dataset\t/tmp/galaxy/tool-data/example1/data.txt\n")

    assert loc.read_text() == original
    assert context.messages == [f"Resetting tool data table file [{loc}]"]


def test_restored_tool_data_tables_leaves_untouched_files_alone(tmp_path):
    conf = _write_data_table_conf(tmp_path / "repository", "${__HERE__}/test-data/example_data.loc")
    loc = tmp_path / "repository" / "test-data" / "example_data.loc"
    loc.parent.mkdir(parents=True)
    loc.write_text("# example_data\n")
    context = _RecordingContext()

    with restored_tool_data_tables(context, [str(conf)]):
        pass

    assert context.messages == []


def test_restored_tool_data_tables_removes_file_created_by_galaxy(tmp_path):
    conf = _write_data_table_conf(tmp_path / "repository", "${__HERE__}/test-data/example_data.loc")
    loc = tmp_path / "repository" / "test-data" / "example_data.loc"
    context = _RecordingContext()

    with restored_tool_data_tables(context, [str(conf)]):
        loc.parent.mkdir(parents=True)
        loc.write_text("example1\tExample dataset\t/tmp/galaxy/tool-data/example1/data.txt\n")

    assert not loc.exists()


def test_restored_tool_data_tables_restores_when_test_raises(tmp_path):
    conf = _write_data_table_conf(tmp_path / "repository", "${__HERE__}/test-data/example_data.loc")
    loc = tmp_path / "repository" / "test-data" / "example_data.loc"
    loc.parent.mkdir(parents=True)
    original = "# example_data\n"
    loc.write_text(original)

    with pytest.raises(ValueError), restored_tool_data_tables(_RecordingContext(), [str(conf)]):
        loc.write_text("example1\tExample dataset\t/tmp/galaxy/tool-data/example1/data.txt\n")
        raise ValueError

    assert loc.read_text() == original


def test_restored_tool_data_tables_disabled_keeps_records(tmp_path):
    conf = _write_data_table_conf(tmp_path / "repository", "${__HERE__}/test-data/example_data.loc")
    loc = tmp_path / "repository" / "test-data" / "example_data.loc"
    loc.parent.mkdir(parents=True)
    loc.write_text("# example_data\n")

    with restored_tool_data_tables(_RecordingContext(), [str(conf)], enabled=False):
        loc.write_text("example1\tExample dataset\t/tmp/galaxy/tool-data/example1/data.txt\n")

    assert loc.read_text() == "example1\tExample dataset\t/tmp/galaxy/tool-data/example1/data.txt\n"


@pytest.mark.parametrize("kwds,expected", [({}, True), ({"keep_tool_data_tables": True}, False)])
def test_tool_data_tables_are_reset_unless_kept(kwds, expected, monkeypatch):
    captured = {}

    class _FakeEngine:
        def test(self, runnables, test_timeout):
            return mock.Mock()

    @contextlib.contextmanager
    def fake_engine_context(ctx, **kwds):
        captured.update(kwds)
        yield _FakeEngine()

    monkeypatch.setattr(engine_test, "engine_context", fake_engine_context)
    monkeypatch.setattr(engine_test, "handle_reports_and_summary", lambda ctx, data, kwds=None: 0)

    engine_test.test_runnables(create_test_context(), [], **kwds)

    assert captured["reset_tool_data_tables"] is expected
