variable "region" {
  description = "Tencent Cloud region"
  type        = string
}

variable "availability_zone" {
  description = "Zone with confirmed PNV6 inventory"
  type        = string
}

variable "image_id" {
  description = "Region-specific x86_64 Ubuntu 22.04 GPU image ID with NVIDIA driver 550+"
  type        = string
}

variable "instance_type" {
  description = "Approved V100-32GB or 80/96GB GPU instance type"
  type        = string
  default     = "PNV6.16XLARGE640"
}

variable "instance_charge_type" {
  description = "POSTPAID_BY_HOUR for pilots or PREPAID after a capacity decision"
  type        = string
  default     = "POSTPAID_BY_HOUR"
  validation {
    condition     = contains(["POSTPAID_BY_HOUR", "PREPAID"], var.instance_charge_type)
    error_message = "instance_charge_type must be POSTPAID_BY_HOUR or PREPAID."
  }
}

variable "prepaid_period_months" {
  description = "Used only when instance_charge_type is PREPAID"
  type        = number
  default     = 1
}

variable "ssh_key_name" {
  description = "Existing Tencent Cloud SSH key name"
  type        = string
}

variable "ssh_allowed_cidr" {
  description = "Single trusted public IP in /32 form"
  type        = string
  validation {
    condition     = can(cidrnetmask(var.ssh_allowed_cidr)) && endswith(var.ssh_allowed_cidr, "/32")
    error_message = "ssh_allowed_cidr must be a single IPv4 /32 CIDR."
  }
}

variable "cos_bucket" {
  description = "Globally unique private COS bucket name including APPID suffix"
  type        = string
}

variable "project_name" {
  type    = string
  default = "muscle-p0"
}
