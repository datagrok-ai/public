import warnings

from typing_extensions import deprecated

from datagrok_api.http_client import HttpClient
from datagrok_api.resources.connections import ConnectionsClient
from datagrok_api.resources.credentials import CredentialsClient
from datagrok_api.resources.files import FilesClient
from datagrok_api.resources.functions import FunctionsClient
from datagrok_api.resources.groups import GroupsClient
from datagrok_api.resources.packages import PackagesClient, PublishedPackagesClient
from datagrok_api.resources.shares import SharesClient
from datagrok_api.resources.tables import TablesClient
from datagrok_api.resources.users import UsersClient


class DatagrokClient:
    """
    A client for interacting with the Datagrok API.

    This class provides convenient access to various Datagrok resources such as files, tables,
    users, groups, functions, shares, and data connections. It handles authentication and wraps
    lower-level HTTP calls with resource clients.

    Parameters
    ----------
    base_url : str
        The base URL of the Datagrok server (e.g., "https://public.datagrok.ai/api").
    api_key : str
        API key for authentication. It can be obtained from the Datagrok user profile page.
        Should typically start with "Bearer ".

    Attributes
    ----------
    files : FilesClient
        Access to file operations like upload, download, and sync.
    functions : FunctionsClient
        Allows calling and managing Datagrok functions.
    groups : GroupsClient
        Provides access to user and group management operations.
    tables : TablesClient
        Allows reading and uploading Datagrok tables (datasets).
    shares : SharesClient
        Manage entity sharing and permissions.
    users : UsersClient
        Provides information about platform users.
    connections : ConnectionsClient
        Interact with DataConnections (e.g., Postgres, Snowflake, S3, etc.).
    packages : PackagesClient
        List and retrieve Datagrok packages.
    published_packages : PublishedPackagesClient
        List and retrieve published package versions.
    credentials : CredentialsClient
        Manage credentials for any entity (connections, packages, etc.).

    Examples
    --------
    Initialize a client
    
    >>> from datagrok_api import DatagrokClient

    >>> grok = DatagrokClient(base_url="https://public.datagrok.ai/api", api_key="Bearer <your-token>")
    
    Download table from server as pd.DataFrame

    >>> tables = grok.tables.download("JohnDoe:MyTable")

    Run a server-side function

    >>> result = grok.functions.call("JohnDoe:MyFunction", {"a": 1, "b": 2})
    >>> print(result)

    Upload a local file

    >>> uploaded_file = grok.files.upload("data.csv")

    Get current user info

    >>> me = grok.users.current()
    >>> print(me.first_name)

    Find and update a group

    >>> group = grok.groups.find("Chemists")[0]
    >>> group.description = "Updated description"
    >>> grok.groups.save(group)

    Create or modify a connection

    >>> from datagrok_api.models import DataConnection, FileDataSourceType, Credentials
    >>> creds = Credentials(accessKey="aws-key", secretKey="aws-secret")
    >>> conn = DataConnection(name="My S3 Bucket", data_source=FileDataSourceType.S3, bucket="my-bucket", region="eu-west-1", credentials=creds)
    >>> conn = grok.connections.save(conn)

    Use as a context manager (auto closes session)

    >>> with DatagrokClient("https://public.datagrok.ai/api", "Bearer <your-token>") as grok:
    ...     print(grok.users.current().name)
    """
    
    def __init__(self, base_url: str, api_key: str):
        # Clients before 0.1.0 took (api_key, base_url); old notebooks still pass them positionally.
        if not base_url.startswith('http') and api_key.startswith('http'):
            warnings.warn('DatagrokClient(api_key, base_url) is deprecated, use DatagrokClient(base_url, api_key)',
                          DeprecationWarning, stacklevel=2)
            base_url, api_key = api_key, base_url
        self._http = HttpClient(base_url=base_url, api_key=api_key)
        self.files = FilesClient(client=self._http)
        self.functions = FunctionsClient(client=self._http)
        self.groups = GroupsClient(client=self._http)
        self.tables = TablesClient(client=self._http)
        self.shares = SharesClient(client=self._http)
        self.users = UsersClient(client=self._http)
        self.connections = ConnectionsClient(client=self._http)
        self.packages = PackagesClient(client=self._http)
        self.published_packages = PublishedPackagesClient(client=self._http)
        self.credentials = CredentialsClient(client=self._http)

        
    def close(self):
        self._http.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()

    @deprecated('Use tables.download')
    def download_table(self, name):
        return self.tables.download(name)

    @deprecated('Use tables.upload')
    def upload_table(self, name, dataframe):
        return self.tables.upload(name, dataframe)

    @deprecated('Use tables.create_dashboard')
    def create_dashboard(self, name, table_ids, layout_filename=None):
        return self.tables.create_dashboard(name, table_ids, layout_filename)

    @deprecated('Use shares.share')
    def share_dashboard(self, id, groups, access='View'):
        return self.shares.share(id, groups, access)

    @deprecated('Use files.download')
    def download_file(self, connector, path):
        return self.files.download(connector, path)

    @deprecated('Use files.upload')
    def upload_file(self, connector, path, file_path):
        return self.files.upload(connector, path, file_path)

    @deprecated('Use files.sync_dir')
    def sync_dir(self, connector, remote_path, dir, ext=None, recursive=True, sync_meta_file='.sync_meta.json'):
        return self.files.sync_dir(connector, remote_path, dir, ext, recursive, sync_meta_file)

    @deprecated('Use functions.call')
    def call_function(self, name, invocation_parameters):
        return self.functions.call(name, invocation_parameters)

    @deprecated('Use groups.list')
    def list_groups(self, smart_filter=None, include_personal=False, include_members=False, include_memberships=False):
        return self.groups.list(smart_filter, include_personal, include_members, include_memberships)

    @deprecated('Use groups.find')
    def lookup_groups(self, query):
        return self.groups.find(query)

    @deprecated('Use groups.get')
    def get_group(self, group_id):
        return self.groups.get(group_id)

    @deprecated('Use groups.get_members')
    def get_group_members(self, group_id, admin=None):
        return self.groups.get_members(self.groups.get(group_id), admin)

    @deprecated('Use groups.get_memberships')
    def get_group_memberships(self, group_id, admin=None):
        return self.groups.get_memberships(self.groups.get(group_id), admin)

    @deprecated('Use groups.current')
    def get_current_user_group(self):
        return self.groups.current()

    @deprecated('Use groups.save')
    def save_group(self, group, save_relations=False):
        return self.groups.save(group, save_relations)
