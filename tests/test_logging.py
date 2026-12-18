import re
from pathlib import Path

import dram_rules


def test_every_logger_is_named_after_its_module():
    # One hierarchy, "dram_rules", so a caller configuring it gets every module's messages.
    src = Path(dram_rules.__file__).parent
    calls = {
        (path.relative_to(src).as_posix(), call)
        for path in src.rglob("*.py")
        for call in re.findall(r"getLogger\([^)]*\)", path.read_text())
    }
    assert calls, "no getLogger calls found; is the scan pointed at the package?"
    assert {
        (path, call) for path, call in calls if call != "getLogger(__name__)"
    } == set()
