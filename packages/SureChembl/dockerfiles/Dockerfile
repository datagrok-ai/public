FROM datagrok/demo_db_surechembl:2024.1 AS src

# The 2024-frozen demo parent is Ubuntu 22.04 with hundreds of stale OS packages. Only the
# self-contained conda env with PostgreSQL 16 + RDKit cartridge (/opt/rdkit), the prebuilt database
# and the entrypoint scripts are carried over onto Wolfi (glibc, near-zero CVEs). The unused
# /opt/py27 data-prep env (Python 2.7) is left behind.
FROM cgr.dev/chainguard/wolfi-base AS base

RUN apk upgrade --no-cache && apk add --no-cache bash glibc-locale-en && \
    addgroup -g 2001 grok && \
    adduser -D -u 1001 -G grok -h /home/grok -s /bin/bash grok

COPY --from=src /opt/rdkit /opt/rdkit
COPY --from=src /usr/local/bin/ /usr/local/bin/
COPY --from=src /docker-entrypoint-initdb.d /docker-entrypoint-initdb.d

ENV PATH=/opt/rdkit/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
ENV PGDATA=/home/grok/postgresql/data
ENV LANG=en_US.UTF-8
ENV LC_ALL=en_US.UTF-8
ENV DB_SCHEMA=public,rdk
ENV POSTGRES_USER=superuser
ENV POSTGRES_DB=surechembl
ENV DB_NAME=surechembl
ENV DB_PASSWORD=datagrok
ENV DB_USER=datagrok

# The database was built under glibc 2.35; this base has a newer one, whose en_US.UTF-8 order can
# differ. The indexes that sort text by it are rebuilt here and the recorded collation version is
# refreshed, in a stage of its own so that the final image holds the data once.
FROM base AS db

COPY --from=src --chown=1001:2001 /home/grok /home/grok

USER grok
# The healthcheck's query also proves that the conda PostgreSQL and the RDKit cartridge run on this base.
RUN pg_ctl -D "$PGDATA" -o "-c listen_addresses='' -k /tmp" -w start && \
    for db in $(psql -h /tmp -U "$POSTGRES_USER" -d postgres -tAc "select datname from pg_database where datallowconn"); do \
      printf '%s\n' "select format('reindex index %s', indexrelid::regclass) from pg_index where exists (select 1 from pg_collation c where c.oid = any (indcollation) and c.collname not in ('C', 'POSIX')) \\gexec" | \
        psql -h /tmp -U "$POSTGRES_USER" -d "$db" -v ON_ERROR_STOP=1 && \
      psql -h /tmp -U "$POSTGRES_USER" -d postgres -v ON_ERROR_STOP=1 -c "alter database \"$db\" refresh collation version" || exit 1 ; \
    done && \
    test "$(psql -h /tmp -U "$POSTGRES_USER" -d postgres -tAc "select count(*) from pg_database where datallowconn and datcollversion is distinct from pg_database_collation_actual_version(oid)")" = 0 && \
    test "$(psql -h /tmp -U "$POSTGRES_USER" -d "$POSTGRES_DB" -tAc "select count(*) from rdk.mols where m@>'CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1'")" = 31 && \
    pg_ctl -D "$PGDATA" -m fast -w stop

FROM base

COPY --from=db --chown=1001:2001 /home/grok /home/grok

USER grok
VOLUME /home/grok/postgresql/data
STOPSIGNAL SIGINT
HEALTHCHECK CMD ["docker-healthcheck.sh"]
EXPOSE 5432
ENTRYPOINT ["entrypoint.sh"]
CMD ["postgres"]
