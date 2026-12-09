#!/bin/bash

# ARIANE Backup Script
# Backs up data and cache files

set -euo pipefail

# Configuration
ARIANE_HOME="${ARIANE_HOME:-/home/ubuntu/ariane}"
ARIANE_RUNTIME_DATA_DIR="${ARIANE_RUNTIME_DATA_DIR:-/var/lib/ariane/runtime-data}"
BACKUP_DIR="${BACKUP_DIR:-/backup}"
BACKUP_RETENTION_DAYS="${BACKUP_RETENTION_DAYS:-30}"
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOCK_FILE="${BACKUP_DIR}/.ariane-backup.lock"

# Colors
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

echo -e "${BLUE}========================================${NC}"
echo -e "${BLUE}   ARIANE Backup Script${NC}"
echo -e "${BLUE}========================================${NC}\n"

# Create backup directory
if [ ! -d "$BACKUP_DIR" ]; then
    echo -e "${YELLOW}Creating backup directory: $BACKUP_DIR${NC}"
    install -d -m 0700 "$BACKUP_DIR"
fi

# Check permissions
if [ ! -w "$BACKUP_DIR" ]; then
    echo -e "${RED}Error: No write permission to $BACKUP_DIR${NC}"
    exit 1
fi

exec 9>"$LOCK_FILE"
if ! flock -n 9; then
    echo "Error: another backup is already running" >&2
    exit 1
fi

# Backup 1: Data directory
echo -e "${YELLOW}[1] Backing up data directory...${NC}"
DATA_DIR="$ARIANE_HOME/backend/data"
if [ -d "$DATA_DIR" ]; then
    BACKUP_FILE="$BACKUP_DIR/ariane-data-$TIMESTAMP.tar.gz"
    TEMP_FILE="${BACKUP_FILE}.tmp"
    tar -czf "$TEMP_FILE" -C "$ARIANE_HOME/backend" data/
    tar -tzf "$TEMP_FILE" >/dev/null
    mv "$TEMP_FILE" "$BACKUP_FILE"
    sha256sum "$BACKUP_FILE" > "${BACKUP_FILE}.sha256"
    BACKUP_SIZE=$(du -h "$BACKUP_FILE" | awk '{print $1}')
    echo -e "   ${GREEN}OK Created: $(basename $BACKUP_FILE) (${BACKUP_SIZE})${NC}"
else
    echo -e "   ${RED}ERROR Data directory not found: $DATA_DIR${NC}"
fi

# Backup 2: Immutable review-record database
echo -e "${YELLOW}[2] Backing up review records...${NC}"
REVIEW_DB="$ARIANE_RUNTIME_DATA_DIR/review_records.sqlite3"
if [ -f "$REVIEW_DB" ]; then
    REVIEW_BACKUP="$BACKUP_DIR/ariane-reviews-$TIMESTAMP.sqlite3"
    python3 "$ARIANE_HOME/scripts/server-ops/backup-review-records.py" "$REVIEW_DB" "$REVIEW_BACKUP"
    gzip "$REVIEW_BACKUP"
    gzip -t "${REVIEW_BACKUP}.gz"
    sha256sum "${REVIEW_BACKUP}.gz" > "${REVIEW_BACKUP}.gz.sha256"
    BACKUP_SIZE=$(du -h "${REVIEW_BACKUP}.gz" | awk '{print $1}')
    echo -e "   ${GREEN}OK Created: $(basename ${REVIEW_BACKUP}.gz) (${BACKUP_SIZE})${NC}"
else
    echo -e "   ${YELLOW}No review database exists yet${NC}"
fi

# Backup 3: Classification usage statistics
echo -e "${YELLOW}[3] Backing up classification usage statistics...${NC}"
USAGE_DB="$ARIANE_RUNTIME_DATA_DIR/classification_usage.sqlite3"
if [ -f "$USAGE_DB" ]; then
    USAGE_BACKUP="$BACKUP_DIR/ariane-usage-$TIMESTAMP.sqlite3"
    python3 "$ARIANE_HOME/scripts/server-ops/backup-review-records.py" "$USAGE_DB" "$USAGE_BACKUP"
    gzip "$USAGE_BACKUP"
    gzip -t "${USAGE_BACKUP}.gz"
    sha256sum "${USAGE_BACKUP}.gz" > "${USAGE_BACKUP}.gz.sha256"
    BACKUP_SIZE=$(du -h "${USAGE_BACKUP}.gz" | awk '{print $1}')
    echo -e "   ${GREEN}OK Created: $(basename ${USAGE_BACKUP}.gz) (${BACKUP_SIZE})${NC}"
else
    echo -e "   ${YELLOW}No classification usage database exists yet${NC}"
fi

# Review SQLite is copied before PostgreSQL; undelivered references can be retried.
if [ -f /etc/ariane/phase2-web.env ]; then
    echo "Backing up the Phase 2 catalogue..."
    PHASE2_BACKUP="$BACKUP_DIR/ariane-phase2-$TIMESTAMP.pgdump"
    docker exec ariane-phase2-postgres pg_dump --username=phase2_owner \
        --dbname=phase2_pilot --format=custom > "${PHASE2_BACKUP}.tmp"
    docker exec -i ariane-phase2-postgres pg_restore --list < "${PHASE2_BACKUP}.tmp" >/dev/null
    mv "${PHASE2_BACKUP}.tmp" "$PHASE2_BACKUP"
    sha256sum "$PHASE2_BACKUP" > "${PHASE2_BACKUP}.sha256"
    SNAPSHOT_BACKUP="$BACKUP_DIR/ariane-phase2-snapshots-$TIMESTAMP.tar.gz"
    tar -czf "${SNAPSHOT_BACKUP}.tmp" -C /var/lib/ariane phase2-snapshots/
    tar -tzf "${SNAPSHOT_BACKUP}.tmp" >/dev/null
    mv "${SNAPSHOT_BACKUP}.tmp" "$SNAPSHOT_BACKUP"
    sha256sum "$SNAPSHOT_BACKUP" > "${SNAPSHOT_BACKUP}.sha256"
fi

# Backup 4: Full application directory
echo -e "${YELLOW}[4] Backing up full application...${NC}"
if [ -d "$ARIANE_HOME" ]; then
    BACKUP_FILE="$BACKUP_DIR/ariane-full-$TIMESTAMP.tar.gz"
    TEMP_FILE="${BACKUP_FILE}.tmp"
    tar -czf "$TEMP_FILE" \
        --exclude='venv' \
        --exclude='__pycache__' \
        --exclude='.git' \
        --exclude='*.pyc' \
        -C "$(dirname "$ARIANE_HOME")" "$(basename "$ARIANE_HOME")"
    tar -tzf "$TEMP_FILE" >/dev/null
    mv "$TEMP_FILE" "$BACKUP_FILE"
    sha256sum "$BACKUP_FILE" > "${BACKUP_FILE}.sha256"
    BACKUP_SIZE=$(du -h "$BACKUP_FILE" | awk '{print $1}')
    echo -e "   ${GREEN}OK Created: $(basename $BACKUP_FILE) (${BACKUP_SIZE})${NC}"
else
    echo -e "   ${RED}ERROR Application directory not found: $ARIANE_HOME${NC}"
fi

# List recent backups
echo -e "\n${YELLOW}[5] Recent Backups:${NC}"
find "$BACKUP_DIR" -maxdepth 1 -type f \( -name 'ariane-*.tar.gz' -o -name 'ariane-reviews-*.sqlite3.gz' -o -name 'ariane-usage-*.sqlite3.gz' -o -name 'ariane-phase2-*.pgdump' \) -printf '%TY-%Tm-%Td %TH:%TM %p\n' 2>/dev/null | sort | tail -10

# Cleanup old backups
echo -e "\n${YELLOW}[6] Cleaning up old backups (retention: ${BACKUP_RETENTION_DAYS} days)...${NC}"
DELETED_COUNT=0
while IFS= read -r file; do
    rm -f "$file"
    echo -e "   ${YELLOW}Deleted: $(basename $file)${NC}"
    rm -f "${file}.sha256"
    DELETED_COUNT=$((DELETED_COUNT + 1))
done < <(find "$BACKUP_DIR" -type f \( -name "ariane-*.tar.gz" -o -name "ariane-reviews-*.sqlite3.gz" -o -name "ariane-usage-*.sqlite3.gz" -o -name "ariane-phase2-*.pgdump" \) -mtime "+${BACKUP_RETENTION_DAYS}" 2>/dev/null)

if [ $DELETED_COUNT -eq 0 ]; then
    echo -e "   ${GREEN}No old backups to delete${NC}"
fi

# Summary
echo -e "\n${BLUE}========================================${NC}"
TOTAL_SIZE=$(du -sh "$BACKUP_DIR" | awk '{print $1}')
BACKUP_COUNT=$(find "$BACKUP_DIR" -maxdepth 1 -type f \( -name 'ariane-*.tar.gz' -o -name 'ariane-reviews-*.sqlite3.gz' -o -name 'ariane-usage-*.sqlite3.gz' -o -name 'ariane-phase2-*.pgdump' \) | wc -l)
echo -e "${GREEN}Backup completed at $(date)${NC}"
echo -e "Total backups: ${BACKUP_COUNT}"
echo -e "Total size: ${TOTAL_SIZE}"
echo -e "${BLUE}========================================${NC}\n"
