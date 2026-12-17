#!/bin/sh
# Set a new WebLucy version: tools/bump-version.sh 2.1.1
# Updates the version shown in the top bar, the meta tag and the ?v= query of every
# script and stylesheet in index.html (so browsers load the new files), and adds a
# heading to CHANGELOG.md that still needs its bullet points (in English).
set -e
cd "$(dirname "$0")/.."
NEW="$1"
case "$NEW" in
    [0-9]*.[0-9]*.[0-9]*) ;;
    *) echo "usage: tools/bump-version.sh MAJOR.MINOR.PATCH" >&2; exit 1 ;;
esac
DATE=$(date +%Y-%m-%d)
OLD=$(sed -n 's/.*name="weblucy-version" content="\([^"]*\)".*/\1/p' index.html)
[ -n "$OLD" ] || { echo "no version found in index.html" >&2; exit 1; }
sed -i.bak \
    -e "s/name=\"weblucy-version\" content=\"$OLD\" data-date=\"[0-9-]*\"/name=\"weblucy-version\" content=\"$NEW\" data-date=\"$DATE\"/" \
    -e "s/title=\"Version $OLD, [0-9-]*\">$OLD</title=\"Version $NEW, $DATE\">$NEW</" \
    -e "s/?v=$OLD\"/?v=$NEW\"/g" \
    index.html
rm -f index.html.bak
if ! grep -q "^## $NEW " CHANGELOG.md; then
    awk -v v="$NEW" -v d="$DATE" 'NR==1{print; next} !done && /^## /{print "## " v " (" d ")\n\n- \n"; done=1} {print}' CHANGELOG.md > CHANGELOG.md.tmp
    mv CHANGELOG.md.tmp CHANGELOG.md
fi
echo "WebLucy $OLD -> $NEW ($DATE)"
