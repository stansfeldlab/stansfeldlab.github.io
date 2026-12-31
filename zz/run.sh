mkdir -p a; gh run download 52897894503 -R stansfeldlab/stansfeldlab.github.io -D a -n build-9tg4-dppc
pip download -q --no-deps --no-binary :none: ccd2md -d w 2>/dev/null
cat a/versions.txt | sed 's/^/RR v /'
find a -name "*.mdp" | head -5 | sed 's/^/RR /'
f=$(find a -name "cg-equil*.mdp" | head -1); [ -n "$f" ] && sed 's/^/RR mdp /' "$f"
sed -n '770,900p' a/trial-stalled*.log | cut -c1-200 | sed 's/^/RR L /'
