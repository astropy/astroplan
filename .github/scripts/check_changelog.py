#!/usr/bin/env python3
"""Check that a pull request includes a valid towncrier changelog fragment."""

import json
import os
import re
import sys
import tomllib
import urllib.request
from pathlib import Path, PurePosixPath

BOT_AUTHORS = ("meeseeksmachine", "pre-commit-ci[bot]")
DEFAULT_TYPES = ("feature", "bugfix", "doc", "removal", "misc")


def _next_link(link_header):
    """Return the 'next' URL from a GitHub API Link header, or None."""
    if not link_header:
        return None
    for part in link_header.split(","):
        match = re.match(r'\s*<([^>]+)>\s*;\s*rel="next"', part)
        if match:
            return match.group(1)
    return None


def fetch_pr_files(api_url, repo, pr_num, token):
    """Return all file paths modified in a pull request."""
    url = f"{api_url}/repos/{repo}/pulls/{pr_num}/files?per_page=100"
    headers = {
        "Accept": "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28",
        "User-Agent": "astroplan-check-changelog",
    }
    if token:
        headers["Authorization"] = f"Bearer {token}"

    filenames = []
    while url:
        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.load(resp)
            filenames.extend(item["filename"] for item in data)
            url = _next_link(resp.headers.get("Link"))
    return filenames


def fragment_dirs_and_types(toml_cfg):
    """Extract configured towncrier fragment directories and valid types."""
    towncrier = toml_cfg.get("tool", {}).get("towncrier")
    if towncrier is None:
        raise KeyError("Missing [tool.towncrier] section in pyproject.toml.")

    if "type" in towncrier:
        types = tuple(t["directory"] for t in towncrier["type"])
    else:
        types = DEFAULT_TYPES

    sections = [s["path"] for s in towncrier.get("section", [{"path": ""}])]
    if towncrier.get("directory"):
        base = PurePosixPath(towncrier["directory"])
        dirs = [base / section for section in sections]
    else:
        base = PurePosixPath(
            towncrier.get("package_dir", "."), towncrier.get("package", "")
        )
        dirs = [base / section / "newsfragments" for section in sections]

    return dirs, types


def find_fragments(filenames, section_dirs):
    """Return PR files that look like changelog fragments in section_dirs."""
    matches = []
    for fname in filenames:
        path = PurePosixPath(fname)
        if path.parent in section_dirs and re.match(r"^\d+", path.name):
            matches.append(fname)
    return matches


def check_changelog(event, toml_cfg, modified_files, bot_username="changelog-bot"):
    """Validate changelog fragments for a PR event.

    Returns ``(ok, message)``.
    """
    try:
        cl_config = toml_cfg["tool"][bot_username]["towncrier_changelog"]
    except KeyError:
        return False, f"Missing [tool.{bot_username}.towncrier_changelog] section."

    if not cl_config.get("enabled", False):
        return True, "Skipping towncrier changelog check (disabled in config)."

    pr = event["pull_request"]
    pr_num = event["number"]
    pr_author = pr["user"]["login"]
    pr_labels = [label["name"] for label in pr["labels"]]

    if pr_author in BOT_AUTHORS:
        return True, f'Skipping towncrier changelog check for bot "{pr_author}".'

    noop_label = cl_config.get("changelog_noop_label", "skip-changelog-checks")
    if noop_label in pr_labels:
        return (
            True,
            f'Skipping towncrier changelog check because "{noop_label}" label is set.',
        )

    section_dirs, valid_types = fragment_dirs_and_types(toml_cfg)
    matching_files = find_fragments(modified_files, section_dirs)

    skip_label = cl_config.get("changelog_skip_label")
    if skip_label and skip_label in pr_labels:
        if matching_files:
            files_str = "\n".join(matching_files)
            return (
                False,
                f'Changelog entry exists when "{skip_label}" label is set:\n{files_str}',
            )
        return (
            True,
            f'Skipping towncrier changelog check because "{skip_label}" label is set.',
        )

    if not matching_files:
        dirs_str = "\n".join(str(d) for d in section_dirs)
        return (
            False,
            f"No changelog file was added in the expected directory for PR {pr_num}:\n"
            f"{dirs_str}",
        )

    bad_types = []
    bad_numbers = []
    verify_pr_number = cl_config.get("verify_pr_number", False)
    for fname in matching_files:
        components = PurePosixPath(fname).name.split(".")
        if len(components) < 2 or components[1] not in valid_types:
            bad_types.append(fname)
        if verify_pr_number and components[0] != str(pr_num):
            bad_numbers.append(fname)

    if bad_types:
        files_str = "\n".join(bad_types)
        return (
            False,
            f"Changelog file(s) in PR {pr_num} must use one of the configured types "
            f"{list(valid_types)}:\n{files_str}",
        )

    if bad_numbers:
        files_str = "\n".join(bad_numbers)
        return (
            False,
            f"Changelog file number(s) do not match PR {pr_num}:\n{files_str}",
        )

    files_str = "\n".join(matching_files)
    return True, f"Changelog file correctly added for PR {pr_num}:\n{files_str}"


def main():
    event_name = os.environ.get("GITHUB_EVENT_NAME", "")
    if not event_name.startswith("pull_request"):
        print(f"No-op for event {event_name!r}.")
        return 0

    event_path = Path(os.environ["GITHUB_EVENT_PATH"])
    event = json.loads(event_path.read_text(encoding="utf-8"))

    pyproject_path = Path("pyproject.toml")
    if not pyproject_path.is_file():
        print(f"No pyproject.toml found at {pyproject_path.resolve()}.")
        return 1
    toml_cfg = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))

    bot_username = os.environ.get("BOT_USERNAME", "changelog-bot")
    api_url = os.environ.get("GITHUB_API_URL", "https://api.github.com")
    repo = event["pull_request"]["base"]["repo"]["full_name"]
    pr_num = event["number"]
    token = os.environ.get("GITHUB_TOKEN")

    modified_files = fetch_pr_files(api_url, repo, pr_num, token)
    ok, message = check_changelog(
        event, toml_cfg, modified_files, bot_username=bot_username
    )
    print(message)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
