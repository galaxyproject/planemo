import os

NO_GLOB_2 = "glob2 library unavailabile, please install with pip install glob2."

try:
    from glob2.impl import Globber
except ImportError:
    Globber = None


if Globber is not None:

    class _SymlinkFollowingGlobber(Globber):
        """Globber whose ``**`` descends into symlinked directories.

        glob2 lists a symlinked directory but never its contents, so a
        directory symlink in a repository was realized as an empty
        directory and silently dropped from the shed tarball.
        """

        def walk(self, top, followlinks=True, sep=None):
            return self._walk(top, frozenset())

        def _walk(self, top, ancestors):
            # Tracking the resolved paths above ``top`` stops symlink cycles.
            real_top = os.path.realpath(top)
            if real_top in ancestors:
                return
            try:
                names = self.listdir(top)
            except OSError:
                return
            yield top, names
            ancestors = ancestors | {real_top}
            for name in names:
                yield from self._walk(os.path.join(top, name), ancestors)

    _glob = _SymlinkFollowingGlobber().glob
else:
    _glob = None


def glob(*args, **kwds) -> list[str]:
    if _glob is None:
        raise Exception(NO_GLOB_2)
    return _glob(*args, **kwds)


__all__ = ("glob",)
