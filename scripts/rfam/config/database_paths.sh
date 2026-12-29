export RFAM_CM=/beegfs/xuhuan/database/rfam/Rfam-15.1.cm
export RFAM_CLAN=/beegfs/xuhuan/database/rfam/Rfam-15.1.clanin
for file in "$RFAM_CLAN" "$RFAM_CM" "$RFAM_CM".i1{f,i,m,p}; do
    [[ -s "$file" && -r "$file" ]] || { echo "Missing or unreadable: $file" >&2; exit 1; }
done
