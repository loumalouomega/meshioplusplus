#!/bin/bash
# Download the corpora the last fuzz run kept (doc/fuzzing.md).
#
#   tools/fuzz/fetch_corpus.sh CORPUS_DIR ARTIFACT_NAME...
#
# Looks through the finished runs of fuzz.yml on the default branch, newest first,
# and takes each artifact from the first run that has it. Needs `gh` with GH_TOKEN
# and `actions: read`. Always succeeds: without a corpus the campaign starts from
# its seeds, as the first one did.
set -u
DIR=$1
shift
mkdir -p "$DIR"
runs=$(gh run list --repo "$GITHUB_REPOSITORY" --workflow fuzz.yml --status completed \
    --branch "${DEFAULT_BRANCH:-master}" --limit 30 --json databaseId,event \
    --jq '.[] | select(.event != "pull_request") | .databaseId') || runs=
for name in "$@"; do
    from=
    for run in $runs; do
        if gh run download "$run" --repo "$GITHUB_REPOSITORY" --name "$name" \
            --dir "$DIR" 2> /dev/null; then
            from=$run
            break
        fi
    done
    if [ -n "$from" ]; then
        echo "$name: from run $from"
    else
        echo "$name: no earlier corpus, starting from the seeds"
    fi
done
exit 0
