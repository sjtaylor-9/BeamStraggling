# BeamStraggling
Codes to create a TRIM.DAT input file for a Gaussian ion beam incident on a target and to analyse the TRIM outputs for energy straggling and scattering angles of the beam ions that escape the target. 

## Set-up
The repository runs the code from a Docker image so that the user does not need to create an individual Python/Conda environment. On an Ubuntu/Debian system, Docker Engine can be installed with `sudo` permissions using the following commands:
```bash
sudo apt update
sudo apt install -y docker.io
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"
```
To activate the Docker group membership, either log out and back in so it applies across all terminals, or run `newgrp docker` for the current terminal session. If Docker has been installed and configured correctly, docker ps should print an empty table with headers:
```bash
CONTAINER ID   IMAGE     COMMAND   CREATED   STATUS    PORTS     NAMES
```
