# usage: tap.sh out.csv "ADQL" ; retries on overload
for i in $(seq 14); do timeout 40 curl -s --data-urlencode "QUERY=$2" -d REQUEST=doQuery -d LANG=ADQL -d FORMAT=csv https://gea.esac.esa.int/tap-server/tap/sync -o "$1"; grep -q -i '<html\|SERVICE ERR' "$1" || { [ -s "$1" ] && break; }; sleep 3; done; echo "$1 $(wc -l < "$1")"
