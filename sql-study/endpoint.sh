set -euo pipefail
mkdir -p logs out tmp
test ! -f chosen.json
python3 -u having.py inputs
cmp pools.json ../round-1/pools.json
for tag in pilot endpoint; do
  for op in retail click;do for k in 1 2 3 4 5 6;do echo "$tag $op $k";done;done | xargs -n3 -P12 bash -c 'nice -n 12 python3 -B endpoint.py "$@" >"logs/$1-$2-$3" 2>&1' _
  if [ "$tag" = pilot ]; then python3 endpoint.py choose; cat chosen.json; fi
done
python3 endpoint.py summary >results.log
