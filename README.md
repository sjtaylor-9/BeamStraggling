# BeamStraggling
Codes to create a TRIM.DAT input file for a Gaussian ion beam incident on a target and to analyse the TRIM outputs for energy straggling and scattering angles of the beam ions that escape the target. 

## Set-up
The repository runs the code from a Docker image so that the user does not need to create an individual environment. On an Ubunut/Debian system, Docker engine can be installed with sudo permissions using the following commands:
\\\
sudo apt update
sudo apt install -y docker.io
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"
\\\
To activate the Docker installation, you can either log out and back in so that it is active across all terminals or you can run \\\newgrp docker\\\ so that it is active in the current terminal. If Docker has been installed correctly, then \\\docker ps\\\ should print an empty table with headers: \\\ CONTAINER ID   IMAGE     COMMAND   CREATED   STATUS    PORTS     NAMES \\\.
