```
git clone git@bitbucket.org:irccit/gencode.git gencode
docker run --rm -it -u `id -u`:`id -g` -v gencode:/opt/bioinfotree/task/genocde/ imolineris/bit:wip-rnaseq.0.4
cd /opt/bioinfotree/task/genocde/datastet/<SPECIES>/<VERSION>
bmake CORES=12 GRC<version>.primary_assembly.star_index/`STAR --version`/SA
```