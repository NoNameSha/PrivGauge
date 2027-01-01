set -euo pipefail
mkdir -p out tmp logs
test ! -f frozen.json
python3 -u having.py inputs
for tag in pilot alt null; do
    for op in retail click; do for k in 1 2 3 4 5 6; do echo "$tag $op $k"; done; done | xargs -n3 -P12 bash -c 'nice -n 12 python3 -u having.py "$@" >"logs/$1-$2-$3" 2>&1' _
    if [ "$tag" = pilot ]; then python3 -u having.py freeze; fi
    echo finished "$tag"
done
