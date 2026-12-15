#!/usr/bin/env bash
# shellcheck disable=SC2034
# Shared adapter for independently verified app/runtime/data artifacts. Metadata
# is parsed as values, never evaluated as shell code. The assigned variables
# and arrays form this sourced library's public interface to both launchers.
load_split_layout() {
  local resolved key value layout_dir
  layout_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
  resolved="$(python3 "${layout_dir}/release-artifacts.py" "$@")" || return $?
  app_bundle_dir=""; app_dir=""; app_entry_dir=""; app_layout=""; app_scripts_dir=""
  app_validator=""; app_validator_container=""; app_root_container=""
  local_image_root=""; app_manifest_sha256=""; descriptor_sha256=""
  runtime_base_image=""
  while IFS='=' read -r key value; do
    case "${key}" in
      IMAGE_REF) image_ref="${value}" ;;
      RUNTIME_COMMIT) runtime_commit="${value}" ;;
      APP_COMMIT) git_commit="${value}" ;;
      APP_LAYOUT) app_layout="${value}" ;;
      APP_BUNDLE_DIR) app_bundle_dir="${value}" ;;
      APP_DIR) app_dir="${value}" ;;
      APP_ENTRY_DIR) app_entry_dir="${value}" ;;
      APP_SCRIPTS_DIR) app_scripts_dir="${value}" ;;
      APP_VALIDATOR) app_validator="${value}" ;;
      DATA_DIR) data_dir="${value}" ;;
      DATA_SCHEMA) data_schema="${value}" ;;
      DATA_COMMIT) data_commit="${value}" ;;
      DATA_ID) data_id="${value}" ;;
      DATA_RELEASE_DIR) data_release_dir="${value}" ;;
      DATA_MANIFEST) data_manifest="${value}" ;;
      APP_MANIFEST_SHA256) app_manifest_sha256="${value}" ;;
      RUNTIME_INPUT_SHA256) runtime_input_sha256="${value}" ;;
      RUNTIME_BASE_IMAGE) runtime_base_image="${value}" ;;
      DESCRIPTOR_SHA256) descriptor_sha256="${value}" ;;
    esac
  done <<< "${resolved}"
  [[ -n "${app_bundle_dir}" && -n "${app_dir}" && -n "${app_entry_dir}" &&
     -n "${app_validator}" && -n "${app_manifest_sha256}" && -n "${runtime_base_image}" ]] || return 65
  case "${app_layout}" in
    flat)
      [[ -z "${app_scripts_dir}" &&
         "${app_dir}" == "${app_bundle_dir}/pubapp" &&
         "${app_entry_dir}" == "${app_dir}" &&
         "${app_validator}" == "${app_bundle_dir}/data/generation/verify_release_data.R" ]] || return 65
      app_root_container=/srv/islet-explorer/pubapp
      local_image_root=/srv/islet-explorer/pubapp/www/local_images
      app_validator_container=/srv/islet-explorer/app-bundle/data/generation/verify_release_data.R
      app_mounts=(--volume "${app_dir}:${app_root_container}:ro"
                  --volume "${app_bundle_dir}:/srv/islet-explorer/app-bundle:ro")
      ;;
    legacy)
      [[ -n "${app_scripts_dir}" &&
         "${app_dir}" == "${app_bundle_dir}/app" &&
         "${app_entry_dir}" == "${app_dir}/shiny_app" &&
         "${app_scripts_dir}" == "${app_bundle_dir}/scripts" &&
         "${app_validator}" == "${app_scripts_dir}/verify_release_data.R" ]] || return 65
      app_root_container=/srv/islet-explorer/app/shiny_app
      local_image_root=/srv/islet-explorer/app/shiny_app/www/local_images
      app_validator_container=/srv/islet-explorer/app-bundle/scripts/verify_release_data.R
      app_mounts=(--volume "${app_dir}:/srv/islet-explorer/app:ro"
                  --volume "${app_scripts_dir}:/srv/islet-explorer/scripts:ro"
                  --volume "${app_bundle_dir}:/srv/islet-explorer/app-bundle:ro")
      ;;
    *) return 65 ;;
  esac
  app_checks=(--expected-app "${app_dir}" --expected-data "${data_dir}"
              --expected-app-sha256 "${app_manifest_sha256}")
}

check_split_runtime() {
  local layout inputs revision base_image
  layout="$(podman image inspect --format '{{ index .Labels "io.islet-explorer.runtime-layout" }}' "${image_ref}")" || return $?
  inputs="$(podman image inspect --format '{{ index .Labels "io.islet-explorer.runtime-inputs-sha256" }}' "${image_ref}")" || return $?
  revision="$(podman image inspect --format '{{ index .Labels "org.opencontainers.image.revision" }}' "${image_ref}")" || return $?
  base_image="$(podman image inspect --format '{{ index .Labels "org.opencontainers.image.base.name" }}' "${image_ref}")" || return $?
  [[ "${layout}" == split-v1 && "${inputs}" == "${runtime_input_sha256}" && "${revision}" == "${runtime_commit}" && "${base_image}" == "${runtime_base_image}" ]] || {
    echo 'ERROR: runtime layout, build inputs, base image or build revision differ from the verified runtime artifact.' >&2
    return 65
  }
}
