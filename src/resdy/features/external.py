'''
Houses functionality for controlling the launches of external programmes.
All measurements utilising external programmes should use go through functions
within this script.
'''
import subprocess

#: Seconds an external program may run when the feature gives no limit.
DEFAULT_PROGRAM_LIMIT = 200


def run_program(command, timeout=DEFAULT_PROGRAM_LIMIT, check=True, **kwargs):
    '''
    Run an external program and wait for it to end.

    :param command: the program and its arguments.
    :type command: list
    :param timeout: seconds the program may run. At the limit the program is ended and
        :class:`subprocess.TimeoutExpired` is raised. None means no limit. Keep it below the
        ``parallel_timeout`` of the measurement, so that the program is ended here and not
        left running by a worker that is stopped.
    :type timeout: int, float, None
    :param check: when True, a program that ends with an error code raises
        :class:`subprocess.CalledProcessError`. Give False to ignore the code.
    :type check: bool
    :param kwargs: passed to :func:`subprocess.run`, for example ``stdout``, ``stderr`` or
        ``cwd``.
    :returns: what :func:`subprocess.run` returns for the program.
    :rtype: subprocess.CompletedProcess
    '''
    return subprocess.run(command, check=check, timeout=timeout, **kwargs)
