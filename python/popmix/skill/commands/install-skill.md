# popmix install-skill

Install this agent skill (SKILL.md and one file per command, shipped
inside the popmix package) into `~/.claude/skills/popmix`, where Claude
Code finds personal skills, or into any directory.

## Synopsis

```text
popmix install-skill [--dest DIR] [--force]
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--dest` | text (path) | `~/.claude/skills/popmix` | Directory to install into (`~` is expanded). For a project skill, use `.claude/skills/popmix` in the project. |
| `--force` | flag | off | Replace an earlier copy of the popmix skill at `--dest` (for example after upgrading popmix). Without it the command leaves an existing copy alone and exits 1. |

## Inputs and outputs

Copies the skill files from the package (`popmix/skill/`) into `--dest`
and prints `Installed the popmix <version> skill (<n> files) to DEST`. It
fills an empty directory at `--dest`, but never replaces a directory holding
anything other than a popmix skill, even with `--force`.

## Examples

```bash
# runs
popmix install-skill --dest skills/popmix
popmix install-skill --dest skills/popmix --force
ls skills/popmix/commands
```

```bash
# not run: writes to your home directory
popmix install-skill
popmix install-skill --force
popmix install-skill --dest .claude/skills/popmix
```

## Reading the result

Claude Code loads the skill in new sessions. SKILL.md states the popmix
version it documents (`This skill documents popmix X.`), which should match
`popmix --version`.

## Caveats

- The skill is versioned with popmix: after `pip install -U popmix`, run
  `popmix install-skill --force` so the documentation matches the CLI.
- `--force` replaces the whole directory, including files added to it.

## Reference

None; Claude Code's skills directory layout (`~/.claude/skills/<name>/SKILL.md`).
