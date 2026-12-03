VERSION ?= 0.2.0

.PHONY: refs blastdb classifier test docker docker-push clean

refs:
	bash scripts/pull_refs.sh

blastdb:
	makeblastdb -in data/prrsv2/reference_clean.fasta -dbtype nucl -out data/prrsv2/reference_db
	makeblastdb -in data/prrsv1/reference_clean.fasta -dbtype nucl -out data/prrsv1/reference_db

classifier:
	cd classifier && cargo build --release

test:
	cd classifier && cargo test

docker:
	docker build -t propenster/prrsifier:$(VERSION) -t propenster/prrsifier:latest .

docker-push: docker
	docker push propenster/prrsifier:$(VERSION)
	docker push propenster/prrsifier:latest

clean:
	rm -rf scratch/ temp/
	cd classifier && cargo clean
