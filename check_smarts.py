import django
from django.conf import settings

settings.configure(
    SECRET_KEY="x",
    DEBUG=True,
    INSTALLED_APPS=["django.contrib.contenttypes", "django.contrib.auth", "django_rdkit"],
    DATABASES={"default": {"ENGINE": "django.db.backends.postgresql", "NAME": "x"}},
)
django.setup()

from django.db import models
from django.db.models import Value
from django_rdkit import models as rdm
from django_rdkit.models import MOL_FROM_SMARTS, MOL_FROM_SMILES

class Tmp(models.Model):
    mol = rdm.MolField(null=True, blank=True)
    fp = rdm.BfpField(null=True, blank=True)
    class Meta:
        app_label = "django_rdkit"


def sql(qs):
    return str(qs.query)

print("exact string:")
print(sql(Tmp.objects.filter(mol__exact="CC")))
print()
print("hassubstruct string:")
print(sql(Tmp.objects.filter(mol__hassubstruct="c1ccccc1")))
print()
print("hassubstruct MOL_FROM_SMILES:")
print(sql(Tmp.objects.filter(mol__hassubstruct=MOL_FROM_SMILES(Value("c1ccccc1")))))
print()
print("hassubstruct MOL_FROM_SMARTS:")
print(sql(Tmp.objects.filter(mol__hassubstruct=MOL_FROM_SMARTS(Value("[#6]")))))
