R=repos/stansfeldlab/stansfeldlab.github.io
for i in 52897908153 52897894503; do gh api "$R/actions/runs/$i/artifacts" --jq '.artifacts[]|[.id,.name,.size_in_bytes]|@tsv' | sed "s/^/RR $i /"; mkdir -p a/$i; gh run download $i -R stansfeldlab/stansfeldlab.github.io -D a/$i 2>&1 | tail -2 | sed 's/^/RR /'; done
find a -type f -size -400k | grep -iE "log|txt|json|Energy|info" | sed 's/^/RR f /' | head -60
for f in $(find a -name "trial*.log"); do echo "RR == $f $(wc -l < $f)"; grep -nE "rror|arn|nan|Outer|Inner|Traceback|membrane|Fmax|Potential|atom|LINCS|box|Killed|memory" "$f" | tail -45 | cut -c1-240 | sed 's/^/RR /'; done
