set -eo pipefail
export LC_ALL=C
for i in 17123 17197;do
 gzip -dc $i.gz | awk -F, 'NR==5{n=$2+0} NR==10{print} NR>10 && ((NR-11)%n==0 || $1=="rs1625895"){print} END{if(NR!=10+88*n)exit 1}' > $i.rows
done
grep '^rs1625895,' 17197.rows > 17197.snps
