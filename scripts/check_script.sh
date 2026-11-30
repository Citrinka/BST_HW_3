for f in data/raw/*.gz data/reference/*.gz; do
    gzip -t "$f" && echo "OK $f"
done
