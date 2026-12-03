"""Under pytest, a test fails when any of its checks failed. The suites record failed checks in their module's FAIL list
and print every check, so that run as scripts they report all checks at once (independent review, finding 1: before
this hook, pytest counted a test as passed whatever its checks found)."""
import pytest


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_call(item):
    fails = getattr(item.module, 'FAIL', None)
    before = len(fails) if fails is not None else 0
    outcome = yield
    if fails is not None and len(fails) > before and outcome.excinfo is None:
        outcome.force_exception(AssertionError(f'failed checks: {fails[before:]}'))
