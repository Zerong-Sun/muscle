output "gpu_host_public_ip" {
  value       = tencentcloud_instance.p0.public_ip
  description = "Restrict and record this host in the private Ansible inventory"
}

output "gpu_instance_type" {
  value = tencentcloud_instance.p0.instance_type
}

output "evidence_bucket" {
  value = tencentcloud_cos_bucket.evidence.bucket
}
