import os

import yaml

from planemo.database.postgres_docker import stop_postgres_docker
from .test_utils import (
    CliTestCase,
    skip_unless_environ,
    skip_unless_executable,
)


class ProfileCommandsTestCase(CliTestCase):
    def _profile_commands(self, database_type="postgres"):
        with self._isolate() as test_directory:
            global_options = ["--directory", os.path.join(test_directory, "planemo-workspace")]
            result = self._check_exit_code([*global_options, "profile_list"])
            assert "profile1234" not in result.output
            self._check_exit_code([*global_options, "profile_create", "profile1234", "--database_type", database_type])
            result = self._check_exit_code([*global_options, "profile_list"])
            assert "profile1234" in result.output
            self._check_exit_code([*global_options, "profile_delete", "profile1234"])
            result = self._check_exit_code([*global_options, "profile_list"])
            assert "profile1234" not in result.output, result.output

    @skip_unless_environ("PLANEMO_ENABLE_POSTGRES_TESTS")
    @skip_unless_executable("psql")
    def test_profile_commands(self):
        self._profile_commands()

    @skip_unless_executable("docker")
    def test_profile_commands_docker(self):
        try:
            self._profile_commands(database_type="postgres_docker")
        finally:
            stop_postgres_docker()

    @skip_unless_environ("PLANEMO_ENABLE_POSTGRES_TESTS")
    @skip_unless_executable("singularity")
    def test_profile_commands_singularity(self):
        self._profile_commands(database_type="postgres_singularity")

    def test_profile_commands_sqlite(self):
        self._profile_commands(database_type="sqlite")

    def test_profile_job_config_init_tpv_config_file(self):
        with self._isolate() as test_directory:
            workspace = os.path.join(test_directory, "planemo-workspace")
            global_options = ["--directory", workspace]
            self._check_exit_code([*global_options, "profile_create", "profile1234", "--database_type", "sqlite"])
            with open("user.tpv.yml", "w") as fh:
                fh.write("tools: {}\n")
            result = self._check_exit_code(
                [
                    *global_options,
                    "profile_job_config_init",
                    "profile1234",
                    "--docker",
                    "--tpv_config_file",
                    "user.tpv.yml",
                ]
            )

            profile_directory = os.path.join(workspace, "profiles", "profile1234")
            assert os.path.exists(os.path.join(profile_directory, "job_conf.yml"))
            tpv_config_path = os.path.join(profile_directory, "planemo_tpv.yml")
            assert os.path.exists(tpv_config_path)
            assert "planemo_tpv.yml" in result.output
            with open(tpv_config_path) as fh:
                assert "planemo_default" in yaml.safe_load(fh)["destinations"]
