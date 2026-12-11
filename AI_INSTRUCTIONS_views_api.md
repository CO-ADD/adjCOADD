# AI Instructions — Views & APIs (`<app>/views.py`, `urls.py`, `serializers.py`)

See `CONTEXT.md` §3 for the "thin views, fat shared bases" pattern.

## Server-rendered views

### Config-driven pattern (preferred for new apps/models)

Declare one `*_VIEWS` config dict and drive thin subclasses from it (see `dchem/views.py::CHEM_VIEWS`):

```python
MY_VIEWS = {
    'my': {
        'model': My_Model,
        'filter': My_Filter,
        'create_form': My_Form,
        'update_form': My_UpdateForm,
        'pk': 'my_id',
        'title': 'My Models', 'singular': 'My Model',
        'list_name': 'my_list', 'detail_name': 'my_detail',
        'create_name': 'my_create', 'update_name': 'my_update',
        'list_template': 'dapp/my/my_list.html',
        'filter_first': False,   # True only for very large tables (e.g. Chem_Structure)
        'has_detail': True,
    },
}

class My_ListView(LoginRequiredMixin, Filtered_ListView):
    login_url = '/'
    app_name = 'dapp'
    key = None
    def setup(self, request, *args, **kwargs):
        super().setup(request, *args, **kwargs)
        self.cfg = _cfg(self.key)
        self.model = self.cfg['model']
        self.filterset_class = self.cfg['filter']
        self.model_fields = self.model.LIST_VIEW_FIELDS
        self.model_name = self.model.__name__
        self.ordering = ['-acreated_at']
        self.template_name = self.cfg['list_template']
```

### Base classes to reuse (`applib/django/base/views.py`)

- `Filtered_ListView(ListView)` — instantiates the FilterSet from `request.GET`, caches filtered PKs in session, exposes `filter`, `filterset`, `fields`, `querycount`, `has_filters`, `paginate_by`.
- `Base_CreateView` / `Base_UpdateView` — render form → `transaction.atomic(using=self.transaction_use)` → `form.save(commit=False)` → **`instance.save(user=request.user)`** → `ApplicationLog.add(...)` → redirect `HTTP_REFERER`.
- `Base_RemoveView` (SuperUserRequired) — soft delete via `instance.remove(user=…)`.
- `Htmx_UpdateView` — modal/HTMX-friendly update (handles `PUT`, re-renders fragment).
- `File_CreateView`, `Base_DataExportView`.

### Detail view pattern (function-based)

```python
def My_DetailView(req, pk):
    obj = get_object_or_404(My_Model, my_id=pk)
    context = {
        'obj': obj,
        'display_groups': obj.get_display_groups(),       # → detailview/group_display.html
        'calc_groups': obj.get_calculated_display(),      # CALCULATED_FIELDS / @property
    }
    return render(req, 'dapp/my/my_detail.html', context)
```

### Rules

1. Views are **thin** — logic lives in models or `applib/*`. New CRUD = subclass the bases; do not hand-roll form handling.
2. Always pass `user=request.user` into `save()`; wrap multi-step writes in `transaction.atomic(using='<app>')`.
3. List pages for very large tables add the **filter-first guard** (skip full-table COUNT until a filter is applied) — copy `dchem/views.py::Chem_ListView.get_queryset/get_context_data`.
4. Filter-sidebar pages include `templates/utils/sidebar.html`; enable structure search by setting `context.structure_search = True` (see `dsample/forms.py::ABase_Filter.filter_structure`).
5. URL names: `name="<model>_list|_detail|_create|_update|_delete|_report"`. Detail links use `URL_LINKS` from `adjcoadd/constants.py`.

## APIs (DRF)

### Patterns in use

- **List/retrieve/update**: `viewsets.ModelViewSet` routed as `SomeAPI.as_view({'get':'list'})` or `{"patch":"partial_update","post":"update"}` (see `dorganism/urls.py`, `dgene/urls.py`).
- **Plain list**: `apputil/utils/api_class.py::API_ListView` (pagination, `DjangoFilterBackend` via `django_filters`, `order_by`).
- **Token endpoint**: `ddrug/views.py::AppUserTokenObtainPairSerializer` / `AppUserTokenObtainPairView` at `/ddrug/api/token/` (blocks non-app users). Refresh at `/ddrug/api/token/refresh/`.
- Serializers: `serializers.ModelSerializer`, `fields = '__all__'` unless a curated field set is required.

### Rules

1. Import base permission `from applib.django.restapi import IsAppUser` and set `permission_classes = [IsAppUser]`.
2. Auth classes = `[JWTAuthentication, SessionAuthentication]`; DRF settings already set Token+JWT globally.
3. Filtering via `django_filters.rest_framework.DjangoFilterBackend` + a `FilterSet` (reuse the model's `*_Filter` where possible).
4. Add `queryset`, `serializer_class`, `permission_classes` explicitly on every API view — never rely on defaults.
5. New endpoints are registered in the app's `urls.py` under `path('api/<name>', …, name="<name>_api")` and included from `adjcoadd/urls.py`.
6. **No `select_related` across schemas** in querysets — resolve related objects in Python (serializer methods / annotations) when needed.
7. JWT claims use `USER_ID_FIELD='username'` (see `SIMPLE_JWT` in settings) — account for this when reading `request.user`.

## URLs

- Root `adjcoadd/urls.py` includes each app under a prefix: `path('dapp/', include('dapp.urls'))`.
- App `urls.py` lists `path('<action>', View…, name=…)` — keep the `<model>_<action>` naming.
- Custom error handlers (`handler400/403/404/500`) already point at `apputil.views`.
