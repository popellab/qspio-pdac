#!/bin/bash
# Install git hooks from version-controlled .githooks/ directory

echo "Installing git hooks..."

# Create symbolic links from .git/hooks/ to .githooks/
for hook in .githooks/*; do
    if [ -f "$hook" ]; then
        hook_name=$(basename "$hook")
        target=".git/hooks/$hook_name"
        
        # Remove existing hook if it exists
        if [ -e "$target" ]; then
            rm "$target"
            echo "  Removed existing $hook_name"
        fi
        
        # Create symbolic link
        ln -s "../../.githooks/$hook_name" "$target"
        chmod +x "$hook"
        echo "  ✅ Installed $hook_name"
    fi
done

echo "🎉 Git hooks installation complete!"
echo ""
echo "Installed hooks:"
ls -la .git/hooks/ | grep -v "\.sample$" | grep "^l"