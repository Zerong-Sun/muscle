resource "tencentcloud_vpc" "p0" {
  name       = var.project_name
  cidr_block = "10.42.0.0/16"
  tags       = { project = var.project_name, phase = "p0" }
}

resource "tencentcloud_subnet" "p0" {
  name              = var.project_name
  vpc_id            = tencentcloud_vpc.p0.id
  availability_zone = var.availability_zone
  cidr_block        = "10.42.1.0/24"
  route_table_id    = tencentcloud_vpc.p0.default_route_table_id
}

resource "tencentcloud_security_group" "p0" {
  name        = var.project_name
  description = "Gate T GPU host; SSH from one trusted IP only"
  project_id  = 0
  tags        = { project = var.project_name, phase = "p0" }
}

resource "tencentcloud_security_group_rule" "ssh" {
  security_group_id = tencentcloud_security_group.p0.id
  type              = "ingress"
  cidr_ip           = var.ssh_allowed_cidr
  ip_protocol       = "TCP"
  port_range        = "22"
  policy            = "ACCEPT"
  description       = "Project owner SSH"
}

resource "tencentcloud_security_group_rule" "egress" {
  security_group_id = tencentcloud_security_group.p0.id
  type              = "egress"
  cidr_ip           = "0.0.0.0/0"
  ip_protocol       = "ALL"
  policy            = "ACCEPT"
  description       = "Dependency and checkpoint downloads"
}

resource "tencentcloud_instance" "p0" {
  instance_name                           = var.project_name
  availability_zone                       = var.availability_zone
  image_id                                = var.image_id
  instance_type                           = var.instance_type
  instance_charge_type                    = "PREPAID"
  instance_charge_type_prepaid_period     = 1
  instance_charge_type_prepaid_renew_flag = "NOTIFY_AND_MANUAL_RENEW"
  system_disk_type                        = "CLOUD_SSD"
  system_disk_size                        = 200
  vpc_id                                  = tencentcloud_vpc.p0.id
  subnet_id                               = tencentcloud_subnet.p0.id
  orderly_security_groups                 = [tencentcloud_security_group.p0.id]
  key_name                                = var.ssh_key_name
  allocate_public_ip                      = true
  internet_max_bandwidth_out              = 20
  internet_charge_type                    = "TRAFFIC_POSTPAID_BY_HOUR"
  user_data_raw                           = file("${path.module}/cloud-init.yaml")
  tags                                    = { project = var.project_name, phase = "p0" }

  lifecycle {
    prevent_destroy = true
    precondition {
      condition     = can(regex("(PNV6|A100|H100|H800|H20)", upper(var.instance_type)))
      error_message = "The selected instance type is not an approved 80/96GB GPU family."
    }
  }
}

resource "tencentcloud_cbs_storage" "work" {
  storage_name      = "${var.project_name}-work"
  storage_type      = "CLOUD_SSD"
  storage_size      = 2048
  availability_zone = var.availability_zone
  project_id        = 0
  encrypt           = true

  lifecycle {
    prevent_destroy = true
  }
}

resource "tencentcloud_cbs_storage_attachment" "work" {
  storage_id  = tencentcloud_cbs_storage.work.id
  instance_id = tencentcloud_instance.p0.id
}

resource "tencentcloud_cos_bucket" "evidence" {
  bucket            = var.cos_bucket
  acl               = "private"
  versioning_enable = true
  lifecycle_rules {
    id            = "trajectory-tiering"
    filter_prefix = "trajectories/"
    transition {
      days          = 30
      storage_class = "STANDARD_IA"
    }
  }

  lifecycle {
    prevent_destroy = true
  }
}
