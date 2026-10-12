.PHONY: refs blastdb docker clean

refs:
	bash scripts/pull_refs.sh

blastdb: refs
	makeblastdb -in data/prrsv2/reference_clean.fasta -dbtype nucl -out data/prrsv2/reference_db
	makeblastdb -in data/prrsv1/reference_clean.fasta -dbtype nucl -out data/prrsv1/reference_db

classifier:
	cd classifier && cargo build --release

docker:
	docker build -t propenster/prrsifier:0.1.0 .

clean:
	rm -rf scratch/ temp/
	cd classifier && cargo clean