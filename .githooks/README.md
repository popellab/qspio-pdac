# Git Hooks

This directory contains version-controlled git hooks for the QSPIO-PDAC repository.

## Installation

After cloning the repository, install the hooks by running:

```bash
./scripts/install_hooks.sh
```

This creates symbolic links from `.git/hooks/` to the hooks in this directory.

## Available Hooks

### post-commit
- **Purpose**: Auto-generates `parameters.json` when parameter YAML files change
- **Triggers**: After committing changes to `parameters/*.yaml` files
- **Action**: 
  1. Detects YAML parameter changes in the last commit
  2. Runs parameter generation script
  3. Auto-commits the updated `parameters.json` file

### Usage Example

```bash
# 1. Modify parameter files
vim parameters/PDAC/some_param/values.yaml

# 2. Commit your changes
git add parameters/
git commit -m "Update parameter values"

# 3. Post-commit hook automatically:
#    - Generates parameters.json
#    - Commits it with auto-generated message
```

## Manual Override

If you need to generate parameters manually without committing:

```bash
./scripts/generate_parameters.sh
```

## Troubleshooting

If hooks aren't working:
1. Ensure hooks are installed: `./scripts/install_hooks.sh`
2. Check hook permissions: `ls -la .git/hooks/`
3. Verify Python dependencies are available for parameter generation