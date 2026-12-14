# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

.PHONY: test setup clean update-envs update-conda-env update-pixi-env update-conda-lock

test:
	set -e
	# this runs test scenario in test/config.test.yaml
	snakemake -c4 solve_all_networks --configfile config.tutorial.yaml test/config.test.yaml
	# add custom config to tutorial config
	snakemake -c4 solve_all_networks_monte --configfile config.tutorial.yaml test/config.monte_carlo.yaml
	snakemake -c4 solve_sector_networks --configfile config.tutorial.yaml test/config.sector.yaml
	snakemake -c4 solve_sector_networks --configfile config.tutorial.yaml test/config.myopic.yaml
	snakemake -c4 solve_all_networks --configfile config.tutorial.yaml test/config.custom.yaml
	snakemake -c4 solve_all_networks --configfile config.tutorial.yaml test/config.landlock.yaml
	echo "All tests completed successfully."

setup:
	# Add setup commands here
	echo "Setup complete."

clean:
	# Add clean-up commands here
	snakemake -j1 solve_all_networks --delete-all-output --configfile config.tutorial.yaml test/config.custom.yaml
	snakemake -j1 solve_all_networks --delete-all-output --configfile config.tutorial.yaml configs/scenarios/config.NG.yaml
	snakemake -j1 solve_all_networks_monte --delete-all-output --configfile test/config.monte_carlo.yaml
	snakemake -j1 run_all_scenarios --delete-all-output --configfile test/config.landlock.yaml
	snakemake -j1 solve_sector_networks --delete-all-output --configfile test/config.sector.yaml
	snakemake -j1 solve_sector_networks_myopic --delete-all-output --configfile config.tutorial.yaml test/config.myopic.yaml
	echo "Clean-up complete."

# Update locked environments (same platforms as update-locked-env.yml)
# for ENV_PLATFORMS, see
ENV_PLATFORMS ?= linux-64 osx-64 win-64 osx-arm64

# Update all environments (pixi and conda-lock)
update-envs: update-pixi-env
	$(MAKE) update-conda-lock

# Update pixi environment for all platforms
update-pixi-env:
	pixi update $(foreach platform,$(ENV_PLATFORMS),--platform $(platform))

# Update conda-lock files for all platforms using conda-lock
update-conda-lock:
	@set -eu; \
	lock_dir=$$(mktemp -d); \
	trap 'rm -rf "$$lock_dir"' 0; \
	trap 'exit 1' 1 2 3 15; \
	conda-lock lock -f envs/environment.yaml \
		$(foreach platform,$(ENV_PLATFORMS),-p $(platform)) -k env \
		--filename-template "$$lock_dir/{platform}.lock" \
		--lockfile "$$lock_dir/conda-lock.yml"; \
	for platform in $(ENV_PLATFORMS); do \
		{ \
			printf '# SPDX-%s: %s\n#\n# SPDX-%s: %s\n\nname: pypsa-earth\n\n' \
				FileCopyrightText 'PyPSA-Earth and PyPSA-Eur Authors' License-Identifier CC0-1.0; \
			cat "$$lock_dir/$$platform.lock.yml"; \
		} > "$$lock_dir/$$platform.lock.yaml"; \
	done; \
	for platform in $(ENV_PLATFORMS); do \
		mv "$$lock_dir/$$platform.lock.yaml" "envs/$$platform.lock.yaml"; \
	done

# Update conda environment files for all platforms using pixi
update-conda-env:
	@set -eu; \
	lock_dir=$$(mktemp -d); \
	trap 'rm -rf "$$lock_dir"' 0; \
	trap 'exit 1' 1 2 3 15; \
	for platform in $(ENV_PLATFORMS); do \
		pixi workspace export conda-environment --from-lockfile \
			--environment pypsa-earth --platform "$$platform" "$$lock_dir/$$platform.yaml"; \
		{ \
			printf '# SPDX-%s: %s\n#\n# SPDX-%s: %s\n\n' \
				FileCopyrightText 'PyPSA-Earth and PyPSA-Eur Authors' License-Identifier CC0-1.0; \
			cat "$$lock_dir/$$platform.yaml"; \
		} > "$$lock_dir/$$platform.lock.yaml"; \
	done; \
	for platform in $(ENV_PLATFORMS); do \
		mv "$$lock_dir/$$platform.lock.yaml" "envs/$$platform.lock.yaml"; \
	done
