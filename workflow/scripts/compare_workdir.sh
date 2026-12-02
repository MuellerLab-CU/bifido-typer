# Sourced by both comparison rules (rules/compare.smk), so that where they work,
# and what they may delete, is decided in one place.
#
# make_workdir GROUP VARIABLE PATH DATABASE NEED_KB
#   Sets $work to a NEW folder made for this job alone, inside the folder that
#   compare_workdir names (VARIABLE and/or PATH; both empty means inside the
#   project, results/compare/GROUP), and removes it when the job ends however it
#   ends. Only that new folder is ever removed: never the folder named, which
#   may hold anything. Refuses /, the home folder, and anywhere in the database.
#
# file_state FILE...
#   Each file's inode, size and modification time: printed before and after a
#   job, to prove the database's files were not written to.

make_workdir() {
    local group=$1 variable=$2 path=$3 database=$4 need_kb=$5 base value real db free_kb
    if [ -n "$variable" ]; then
        # Read on the node that runs the job ($SLURM_SCRATCH differs per job).
        value=$(printenv "$variable" || true)
        if [ -z "$value" ]; then
            echo "compare_workdir names the variable $variable, which is not set on $(hostname)" >&2
            return 1
        fi
        base="$value$path"
    elif [ -n "$path" ]; then
        base="$path"
    else
        base="results/compare/$group"
        mkdir -p "$base"
    fi
    if [ ! -d "$base" ]; then
        echo "compare_workdir: $base is not an existing folder on $(hostname)" >&2
        return 1
    fi
    real=$(cd "$base" && pwd -P)
    db=$(cd "$database" && pwd -P)
    case "$real" in
        / | "$(cd "$HOME" && pwd -P)")
            echo "compare_workdir: refusing to work directly in $real" >&2
            return 1 ;;
        "$db" | "$db"/*)
            echo "compare_workdir: $real is inside the database" >&2
            return 1 ;;
    esac
    free_kb=$(df -Pk "$real" | awk 'NR == 2 {print $4}')
    if [ "$free_kb" -lt "$need_kb" ]; then
        echo "compare_workdir: $real has $free_kb KB free; $need_kb KB needed" >&2
        return 1
    fi
    # mktemp makes a folder that did not exist before: ours alone.
    work=$(mktemp -d "$real/bifido-typer-$group.XXXXXX")
    workdir_parent=$real
    workdir_group=$group
    trap remove_workdir EXIT
    echo "working in $work"
}

remove_workdir() {
    # Only a folder named as make_workdir names them, inside the one it used.
    case "$work" in
        "$workdir_parent"/bifido-typer-"$workdir_group".??????) rm -rf "$work" ;;
    esac
}

file_state() {
    python -c 'import os, sys; print([(os.stat(f).st_ino, os.stat(f).st_size, os.stat(f).st_mtime_ns) for f in sys.argv[1:]])' "$@"
}

copy_checked() {
    # A plain copy, never a link or a clone, then the same size or an error.
    cp "$1" "$2"
    if [ "$(wc -c < "$1")" != "$(wc -c < "$2")" ]; then
        echo "the copy of $1 is incomplete" >&2
        return 1
    fi
}
